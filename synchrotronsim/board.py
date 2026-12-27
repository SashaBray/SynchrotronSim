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
    board.screen_map("SCR_U05")                                 # тепловая карта экрана по пучку последней серии
    other = board.copy()                                        # ветвление — явная копия
    board.save("workspace/board_0042")                          # документ доски + таблицы для глаз (снимок опыта
    board = lt.Board.load("workspace/board_0042", facility)     # целиком — установка, модель, доска, пучок —
                                                                # lt.Snapshot)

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
Положение вставки ЦЕЛИКОМ: <экземпляр>.dx, dy, dz (м), dyaw, dpitch, droll (рад) — жёсткое тело вокруг центра вставки
(середина входа и выхода по опорной орбите) в рамке входа (как неточность вставки в Errors): каждый её элемент
переносится и поворачивается вместе с ней поверх своего положения (неточность + своё значение доски) — вибрация
вставки на общей опоре.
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
dx…droll (элементов и вставок целиком), fse, зазоры ондуляторов, множители поля вставок <экземпляр>.field.

РЕЗУЛЬТАТЫ — только последней серии и только выбранные (compute ∪ нужды подключённых ящиков): bpm (показания
датчиков: центр пучка за серию в СОБСТВЕННОЙ рамке датчика — строка ядра у сдвинутого датчика уже в его рамке; sum —
сколько частиц в среднем за оборот прошло датчик, «сумма сигнала»), averages (средние x, y, σx, σy, cov_xy на выходе
каждого элемента и в плоскости старта, по живым частицам и оборотам серии — в рамке элемента; вместе с ними pose —
положения сдвинутых элементов {rows, pose (n, 6)}, у меняющихся — среднее за серию), losses (alive — частиц на строке
в среднем за оборот, lost — потери серии по элементам), beam (сводка пучка в начале и в конце серии), tbt:<адреса>
(центры x/y по оборотам выбранных строк), tbt6:<адреса> (полный 6D-вектор средних x, px, y, py, t, δ по оборотам;
только при постоянных настройках серии), disturb (значения возмущений на последнем обороте серии: {адрес: {имя:
значение}}). Экран — screen_map(имя) по запросу: сумма всех источников, чей свет его достаёт (ондуляторы, вставки,
диполи), каждый — по пучку последней серии у себя (центр, угол и размер — из средних серии, в номинальных рамках),
зазоры и множители поля вставок — с доски. Истории доска не хранит:
следующая серия перезаписывает результаты — память не растёт.

ДОКУМЕНТ ДОСКИ (to_dict / from_dict; save / load — файлом): чистые данные (JSON; массивы — synchrotronsim.jsonwire,
{"$nd": [dtype, форма, base64]}) — тот же вид годится для файла и для сети (будущий сервер, клиенты из MATLAB):
format, facility {name, fingerprint}, time {turn, t, T0, chunk}, setpoints {адрес: {kind: number | ramp | signal}},
disturbances {адрес: {имя: сигнал}}, values (фактические), rf_design, compute, every, results (последняя серия),
context. Сигналы — описанием: число, waveforms.Wave (тоны, окно, таблица — отсчёты целиком), отклик SupplyModel;
произвольная функция f(t) — только в памяти (при сохранении — ValueError с подсказкой). Установку доска хранит
ссылкой: в документе — её имя и отпечаток; загрузка — к той же установке (другая — ValueError). save(папка) пишет
board.json и таблицы для глаз (CSV «;», десятичная запятая): parameters.csv (тронутые параметры: проект, уставка,
скорость, фактическое, возмущения), results/bpm.csv, averages.csv, losses.csv, beam.csv."""
from __future__ import annotations

import fnmatch
import io
import json
import math
import os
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
COMPUTE = ("bpm", "averages", "losses", "beam")              # + "tbt:<адрес>[,<адрес>…]", "tbt6:<адрес>[,<адрес>…]"
BOARD_FORMAT = "synchrotronsim.board/1"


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
        self.machine = M                                   # документ машины (экраны: геометрия, источники)
        self.j_of_iid: Dict[str, int] = {}                 # обмотка (instance_id) → элемент ядра j (строка j — выход)
        self.addr_of: List[str] = []                       # j → адрес (первый экземпляр); строка n — "plane"
        self.kind_of: List[str] = []
        self.j_of: Dict[str, int] = {}
        self.elem_of: Dict[str, object] = {}
        self.dev_bends: Dict[str, List[int]] = {}           # экземпляр DeviceType → изгибы (ручка <экз>.field)
        self.dev_rows: Dict[str, List[int]] = {}            # экземпляр DeviceType → все его элементы ядра (положение)
        self._dev_geo: Dict[str, dict] = {}
        self._lat = lat
        self.dev_field = {str(d["name"]): float(d.get("field", 1.0))   # начальный множитель (проект ручки)
                          for d in getattr(lat, "devices", []) or []}
        first_pole: Dict[str, int] = {}
        for j in range(n):
            iids = [str(i) for i in M.instances.instance_id[E.members(j)]]
            for i in iids:
                self.j_of_iid[i] = j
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
            if inst is not None:
                self.dev_rows.setdefault(inst, []).append(j)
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
        # профили поля источника: источник (und_NN класса | экземпляр вставки) → FieldProfile типа
        self.profiles = {}
        for u in unds:
            t = types.get(u.get("type"))
            if t is not None and getattr(t, "profile", None) is not None:
                gid = self.und_gid.get(u["name"])
                if gid:
                    self.profiles[gid] = t.profile
        dev_types = getattr(lat, "device_types", {}) or {}
        for d in (getattr(lat, "devices", []) or []):
            t = dev_types.get(d.get("type"))
            if t is not None and getattr(t, "profile", None) is not None:
                self.profiles[str(d["name"])] = t.profile
        real = fac.rf_mode["kind"] == "sine"                # у идеальных резонаторов настраивать нечего
        self.cavities = [str(c["name"]) for c in (getattr(lat, "cavities", []) or [])] if real else []
        self.has_rf = bool(lat.rf) and real
        self.C = float(lat.length)
        self.beta0 = float(en.beta(lat.energy_mev, lat.particle))
        self.T0 = self.C / (self.beta0 * C_LIGHT)
        self.name = fac.name
        # Проектные частоты: общая ВЧ и каждая резонаторная (по кратности и общей частоте).
        self.rf_freq0 = None
        self.cav_freq0 = {}
        if self.has_rf:
            rf0 = getattr(lat, "rf", None)
            if isinstance(rf0, (tuple, list)) and len(rf0) > 1:
                h_main = float(rf0[1])
            elif isinstance(rf0, dict):
                h_main = float(rf0.get("harmonic", 0.0))
            else:
                h_main = 0.0
            if h_main > 0.0:
                p = getattr(lat, "particle", None)
                electron = (p is not None and abs(float(getattr(p, "mass_mev", 0.0)) - 0.51099895069) < 1e-9
                            and abs(abs(float(getattr(p, "charge", 0.0))) - 1.0) < 1e-12)
                rf_len = self.C if electron else self.C / self.beta0   # как revLen ядра: электрон — периметр
                f_main = h_main * C_LIGHT / rf_len
                self.rf_freq0 = f_main
                for c in (getattr(lat, "cavities", []) or []):
                    h = c.get("harmonic")
                    h = h_main if h in (None, 0, 0.0) else float(h)
                    self.cav_freq0[str(c.get("name"))] = float(h) * C_LIGHT / rf_len
        self._params: Dict[str, Param] = {}

    def param(self, addr: str) -> Param:
        p = self._params.get(addr)
        if p is None:
            p = self._params[addr] = self._resolve(str(addr).strip())
        return p

    def _resolve(self, s: str) -> Param:
        if s.startswith("rf."):
            rest = s[3:]
            if rest in ("volt", "phase", "freq"):
                if not self.has_rf:
                    raise ValueError(f"доска: {s} — у установки {self.name} нет общего ВЧ (резонаторов-долей)")
                unit = "Гц" if rest == "freq" else UNITS[rest]
                design = self.rf_freq0 if rest == "freq" else None
                cmd = "RF_FREQ" if rest == "freq" else "RF_" + rest.upper()
                return Param(s, rest, "rf", cmd, None, design, unit, "rf")
            name, _, p = rest.rpartition(".")
            if p in ("volt", "phase", "freq") and name in self.cavities:
                unit = "Гц" if p == "freq" else UNITS[p]
                design = self.cav_freq0.get(name) if p == "freq" else None
                cmd = "CAV_FREQ" if p == "freq" else "CAV_" + p.upper()
                mode = "cavf" if p == "freq" else "cav"
                return Param(s, p, mode, cmd, name, design, unit, "cavity")
            raise ValueError(f"доска: {s!r} — ВЧ: rf.volt, rf.phase, rf.freq или "
                             f"rf.<резонатор>.volt|phase|freq (резонаторы: "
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
        if p in POSE and obj in self.dev_rows:              # положение вставки целиком (жёсткое тело)
            return Param(s, p, "dpose", None, obj, 0.0, UNITS[p], "device")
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
            out += ["rf.volt", "rf.phase", "rf.freq"]
        out += [f"rf.{c}.{p}" for c in self.cavities for p in ("volt", "phase", "freq")]
        out += [f"undulator.{u}.gap" for u in self.und_gid]
        out += [f"{d}.field" for d in self.dev_bends]
        out += [f"{d}.{p}" for d in self.dev_rows for p in POSE]
        return out if pattern is None else [a for a in out if fnmatch.fnmatchcase(a, pattern)]

    def dev_geo(self, inst: str) -> dict:
        """Геометрия вставки для её положения целиком: центр C и рамка входа (A, U, V) по опорной орбите
        (Lattice.device_frames), номинальные рамки её элементов ядра el (кэш)."""
        g = self._dev_geo.get(inst)
        if g is None:
            import matrix_tracker as mt
            from .facility import _nominal_frames
            fr = self._lat.device_frames()[inst]
            g = self._dev_geo[inst] = dict(C=fr["C"], A=fr["A"], U=fr["U"], V=fr["V"],
                                           el=_nominal_frames(self.machine.elements, self.dev_rows[inst], mt))
        return g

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


def signal_spec(sg, who: str = "сигнал") -> dict:
    """Сигнал → описание (данные): число, waveforms.Wave, отклик SupplyModel. Произвольная функция — ValueError."""
    from .supply import SupplyResponse
    from .waveforms import Wave
    if not callable(sg):
        return {"type": "number", "value": float(sg)}
    if isinstance(sg, Wave):
        tab = None
        if sg.table is not None:
            t0, dt, v, per = sg.table
            tab = {"t0": float(t0), "dt": float(dt), "values": np.asarray(v, float), "periodic": bool(per)}
        return {"type": "wave", "tones": [list(t) for t in sg.tones], "env": None if sg.env is None else list(sg.env),
                "table": tab}
    if isinstance(sg, SupplyResponse):
        return {"type": "supply", "t0": sg.t0, "r0": sg.r0, "y0": sg.y0, "c": sg.c, "slew": sg.slew, "lag_tau": sg.tau}
    raise ValueError(f"{who}: сигнал {type(sg).__name__} — код, а не данные: в файл и по сети он не сохраняется. "
                     f"Задайте его описанием: waveforms.Wave (tone, chirp, table, band_noise…), отклик SupplyModel, "
                     f"рампа request(rate=…, to=…) или число")


def signal_from_spec(d: dict):
    """Описание → сигнал (обратное signal_spec)."""
    from .supply import SupplyResponse
    from .waveforms import Wave
    t = d.get("type")
    if t == "number":
        return float(d["value"])
    if t == "wave":
        tab = d.get("table")
        env = d.get("env")
        return Wave([tuple(float(x) for x in tn) for tn in d.get("tones") or []],
                    None if env is None else (int(env[0]),) + tuple(float(x) for x in env[1:]),
                    None if tab is None else (float(tab["t0"]), float(tab["dt"]), np.asarray(tab["values"], float),
                                              bool(tab["periodic"])))
    if t == "supply":
        return SupplyResponse(d["t0"], d["r0"], d["y0"], d["c"], d["slew"], d["lag_tau"])
    raise ValueError(f"описание сигнала: вид {t!r} неизвестен (number, wave, supply)")


def _csv_num(v) -> str:
    """Число для таблицы человеку (Excel): десятичная запятая; None — пусто."""
    if v is None:
        return ""
    x = float(v)
    return repr(x).replace(".", ",") if math.isfinite(x) else str(x)


def _write_csv(path: str, header: List[str], rows: List[list]) -> None:
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with io.open(path, "w", encoding="utf-8-sig", newline="") as f:
        f.write(";".join(header) + "\n")
        for r in rows:
            f.write(";".join(c if isinstance(c, str) else _csv_num(c) for c in r) + "\n")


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

    def values(self, names: Iterable[str]) -> np.ndarray:
        """Вектор значений по списку имён: параметры доски и координаты BPM.

        Имя параметра — обычный адрес доски (``SP05.QF1A.k1``, ``SP01.SH1A.hkick``);
        имя BPM-координаты — ``SP01.BPM.1.x``, ``SP01.BPM.1.y`` или
        ``SP01.BPM.1.sum``. Значения возвращаются в порядке names как float ndarray.
        Если имени нет или BPM-координата ещё не посчитана — понятная ошибка.
        """
        if isinstance(names, str):
            names = [names]
        else:
            names = list(names)

        bpm = self.bpm
        bpm_index = {} if bpm is None else {str(a): i for i, a in enumerate(bpm["address"])}
        result = []
        for name in names:
            name = str(name)
            if "." in name:
                base, suffix = name.rsplit(".", 1)
                if suffix in ("x", "y", "sum") and base in bpm_index:
                    result.append(float(bpm[suffix][bpm_index[base]]))
                    continue
            try:
                value = self.value(name)
            except (KeyError, ValueError) as exc:
                raise ValueError(f"Board.values: неизвестное имя {name!r}") from exc
            if value is None:
                raise ValueError(f"Board.values: значение {name!r} ещё не известно")
            result.append(float(value))
        return np.asarray(result, float)

    def devices(self, pattern: Optional[str] = None) -> List[dict]:
        """Список элементов/устройств кольца с базовыми полями.

        pattern — необязательный шаблон адреса (например, ``"SP05.*"``).
        Возвращает словари с ключами address, name, kind, length, device,
        group, angle, k1, k2, k3.
        """
        lat = self.lattice
        out = []
        for k, e in enumerate(lat.elements):
            address = lat.address(k)
            if pattern is not None and not fnmatch.fnmatchcase(address, pattern):
                continue
            out.append({
                "address": address,
                "name": e.name,
                "kind": e.kind,
                "length": float(e.L),
                "device": e.device,
                "group": e.group,
                "angle": float(e.angle),
                "k1": float(e.k1),
                "k2": float(e.k2),
                "k3": float(e.k3),
            })
        return out

    def element(self, addr: str):
        """Объект Element по точному адресу элемента (не параметра).

        Например, ``board.element("SP05.QF1A")``; у объекта доступны поля
        kind, L, k1, k2, k3, angle, params и остальные поля Element.
        """
        lat = self.lattice
        try:
            k = lat.addresses().index(str(addr))
        except ValueError:
            raise ValueError(f"доска: нет элемента {addr!r}") from None
        return lat.elements[k]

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

    def request_global(self, addr: str, dX: float = 0.0, dY: float = 0.0, dZ: float = 0.0,
                       rX: float = 0.0, rY: float = 0.0, rZ: float = 0.0) -> "Board":
        """Задаёт статическую позу элемента в системе зала относительно номинала.

        dX/dY/dZ — сдвиг центра в системе зала, м; rX/rY/rZ — вектор поворота
        вокруг центра, рад. Переводит глобальную позу в локальные dx/dy/dz и
        dyaw/dpitch/droll по номинальной рамке элемента и записывает их на доску.
        """
        lat = self.lattice
        try:
            k = lat.addresses().index(str(addr))
        except ValueError:
            raise ValueError(f"доска: нет элемента {addr!r}") from None
        pose = lat.survey()[k]
        from .facility import _global_to_local
        local = _global_to_local([dX, dY, dZ, rX, rY, rZ], pose.axis, pose.uhat, pose.vhat)
        self.request([addr + p for p in (".dx", ".dy", ".dz", ".dyaw", ".dpitch", ".droll")], value=local)
        return self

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

    # ---- документ доски и файл
    def to_dict(self) -> dict:
        """Документ доски — чистые данные (шапка модуля): JSON-совместим через synchrotronsim.jsonwire."""
        from .simulator import facility_fingerprint
        sp = {}
        for a, v in self._set.items():
            if v[0] == "num":
                sp[a] = {"kind": "number", "value": v[1]}
            elif v[0] == "ramp":
                sp[a] = {"kind": "ramp", "start": v[1], "rate": v[2], "to": v[3], "t0": v[4]}
            else:
                sp[a] = {"kind": "signal", "signal": signal_spec(v[1], f"уставка {a}"), "offset": v[2]}
        dist = {a: {nm: signal_spec(sg, f"возмущение {a} [{nm}]") for nm, sg in d.items()}
                for a, d in self._dist.items()}
        return {"format": BOARD_FORMAT,
                "facility": {"name": self._fac.name, "fingerprint": facility_fingerprint(self._fac)},
                "time": {"turn": int(self.turn), "t": self.t, "T0": self.T0, "chunk": int(self.chunk)},
                "setpoints": sp, "disturbances": dist, "values": dict(self._act), "rf_design": dict(self._rf_design),
                "compute": sorted(self._compute), "every": int(self.every), "results": self.last,
                "context": self.context}

    @classmethod
    def from_dict(cls, d: dict, facility) -> "Board":
        """Доска из документа (to_dict) — к той же установке: отпечаток документа и установки совпадают, иначе
        ValueError."""
        from .simulator import facility_fingerprint
        if not str(d.get("format", "")).startswith("synchrotronsim.board/"):
            raise ValueError("не документ доски SynchrotronSim (format synchrotronsim.board/…)")
        b = cls(facility)
        fp = (d.get("facility") or {}).get("fingerprint")
        if fp != facility_fingerprint(facility):
            raise ValueError(f"доска записана для другой установки ({(d.get('facility') or {}).get('name')!r}, "
                             f"отпечаток {fp}), а дана {facility.name!r} ({facility_fingerprint(facility)})")
        tm = d.get("time") or {}
        b.turn, b.chunk = int(tm.get("turn", 0)), int(tm.get("chunk", 0))
        for a, v in (d.get("setpoints") or {}).items():
            a = b._cat.param(a).addr
            k = v.get("kind")
            if k == "number":
                b._set[a] = ("num", float(v["value"]))
            elif k == "ramp":
                b._set[a] = ("ramp", float(v["start"]), float(v["rate"]),
                             None if v.get("to") is None else float(v["to"]), float(v["t0"]))
            elif k == "signal":
                sig = v.get("signal")
                if sig is None:
                    raise ValueError(f"документ доски: уставка {a} вида signal не содержит ключа 'signal'")
                b._set[a] = ("sig", signal_from_spec(sig), float(v.get("offset", 0.0)))
            else:
                raise ValueError(f"документ доски: уставка {a} — вид {k!r} неизвестен (number, ramp, signal)")
        for a, dd in (d.get("disturbances") or {}).items():
            a = b._cat.param(a).addr
            b._dist[a] = {str(nm): signal_from_spec(sg) for nm, sg in dd.items()}
        b._act = {b._cat.param(a).addr: float(v) for a, v in (d.get("values") or {}).items()}
        b._rf_design = {str(a): float(v) for a, v in (d.get("rf_design") or {}).items()}
        b._compute = set(d.get("compute") or [])
        b.every = int(d.get("every", 1))
        b.last = dict(d.get("results") or {})
        b.context = dict(d.get("context") or {})
        return b

    def save(self, path: str) -> str:
        """Доска в папку path: board.json (документ — для загрузки) и таблицы для глаз (CSV «;», десятичная запятая):
        parameters.csv, results/bpm.csv, averages.csv, losses.csv, beam.csv (что посчитано в последней серии).
        Возврат пути к board.json."""
        from .jsonwire import to_jsonable
        doc = to_jsonable(self.to_dict())
        os.makedirs(path, exist_ok=True)
        p = os.path.join(path, "board.json")
        with io.open(p, "w", encoding="utf-8") as f:
            json.dump(doc, f, ensure_ascii=False, indent=1)
        self._save_tables(path)
        return p

    @classmethod
    def load(cls, path: str, facility) -> "Board":
        """Доска из папки (или её board.json) — к установке facility (та же, что при записи: сверка отпечатка)."""
        from .jsonwire import from_jsonable
        p = os.fspath(path)
        if os.path.isdir(p):
            p = os.path.join(p, "board.json")
        with io.open(p, encoding="utf-8") as f:
            return cls.from_dict(from_jsonable(json.load(f)), facility)

    def _save_tables(self, path: str) -> None:
        keys = sorted(set(self._set) | set(self._dist) | set(self._act))
        rows = []
        for a in keys:
            sp = self._set.get(a)
            kind = "проект" if sp is None else {"num": "число", "ramp": "рампа", "sig": "сигнал"}[sp[0]]
            dist = ", ".join(sorted(self._dist.get(a, {})))
            rows.append([a, self.param(a).unit, self.design(a), kind, self.setpoint(a), self.rate(a), self.value(a),
                         dist])
        _write_csv(os.path.join(path, "parameters.csv"),
                   ["address", "unit", "design", "setpoint_kind", "setpoint", "rate_per_s", "value_last_turn",
                    "disturbances"], rows)
        res = os.path.join(path, "results")
        r = self.last.get("bpm")
        if r:
            _write_csv(os.path.join(res, "bpm.csv"), ["address", "x_m", "y_m", "sum"],
                       [[a, x, y, sm] for a, x, y, sm in zip(r["address"], r["x"], r["y"], r["sum"])])
        r = self.last.get("averages")
        if r:
            _write_csv(os.path.join(res, "averages.csv"), ["address", "s_m", "x_m", "y_m", "sx_m", "sy_m", "cxy_m2"],
                       [list(t) for t in zip(r["address"], r["s"], r["x"], r["y"], r["sx"], r["sy"], r["cxy"])])
        r = self.last.get("losses")
        if r:
            _write_csv(os.path.join(res, "losses.csv"), ["address", "s_m", "alive", "lost"],
                       [list(t) for t in zip(r["address"], r["s"], r["alive"], r["lost"])])
        rows = []
        for what in ("beam_start", "beam_end"):
            r = self.last.get(what)
            if r:
                rows.append([what, r["n"], r["n_alive"], *list(r["mean"]), *list(r["std"])])
        if rows:
            co = ("x", "px", "y", "py", "t", "delta")
            _write_csv(os.path.join(res, "beam.csv"), ["when", "n", "n_alive"] + [f"mean_{c}" for c in co]
                       + [f"std_{c}" for c in co], rows)

    # ---- что считать
    def compute(self, *items: str, every: Optional[int] = None, replace: bool = False) -> "Board":
        """Что считать в сериях (кроме нужд подключённых ящиков): "bpm", "averages", "losses", "beam",
        "tbt:<адрес>[,<адрес>…]" — центры x/y по оборотам; "tbt6:<адрес>[,<адрес>…]" — полный 6D-вектор
        средних (x, px, y, py, t, δ) по оборотам (только для постоянных настроек серии, без меняющихся внутри серии параметров).
        Строки — адреса элементов или plane. every — копить каждый every-й оборот ((turn + k) mod every = 0).
        replace=True — заменить набор."""
        bad = [x for x in items if not (x in COMPUTE or (isinstance(x, str) and
                                                          (x.startswith("tbt:") or x.startswith("tbt6:"))))]
        if bad:
            raise ValueError(f"Board.compute: {bad} — допустимы {', '.join(COMPUTE)}, "
                             "tbt:<адрес>[,<адрес>…], tbt6:<адрес>[,<адрес>…]")
        for x in items:
            if x.startswith("tbt:") or x.startswith("tbt6:"):
                prefix = "tbt6:" if x.startswith("tbt6:") else "tbt:"
                for a in x[len(prefix):].split(","):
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
            if not (x in COMPUTE or x.startswith("tbt:") or x.startswith("tbt6:")):
                raise ValueError(f"доска: нужда {x!r} неизвестна")
            if x.startswith("tbt:") or x.startswith("tbt6:"):
                prefix = "tbt6:" if x.startswith("tbt6:") else "tbt:"
                for a in x[len(prefix):].split(","):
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

    @property
    def tbt6(self) -> Optional[dict]:
        """Полные 6D-средние по оборотам: {address, mean (оборот, строка, 6), n (оборот, строка)} или None.
        Координаты mean — (x, px, y, py, t, δ); заказывается через compute("tbt6:<адрес>")."""
        return self.last.get("tbt6")

    # ---- экраны
    def screen_map(self, name: str, quantity: str = "power", mesh: int = 61, point=(0.0, 0.0), beam: bool = True,
                   spectrum: bool = False) -> dict:
        """Тепловая карта фотонного экрана установки — на каждую серию: quantity "power" (Вт/мм²) — сумма ВСЕХ
        источников, чей свет достаёт экран (любой экран, к чему бы ни был привязан): ондуляторы-класс (Льенар, зазоры
        на доске), вставки DeviceType с изгибами (Льенар по траектории через их полюса при <экземпляр>.field на доске;
        кэш по field), диполи (точные карты по траектории с мягким краем — один раз на экран) | "flux" (у диполя —
        поток по траектории на ε_c, у ондулятора — на E₁, без пучка); mesh — сетка.
        beam=True — по ПУЧКУ ПОСЛЕДНЕЙ СЕРИИ (нужны средние: board.compute("averages"); самописец со screen: заказывает
        их сам): каждый источник — по своему пучку: центр и угол (по строкам на входе и выходе источника, в
        номинальных рамках — сдвинутый магнит пятно не двигает, двигает пучок) сдвигают источник, размер пучка
        (подгонка σ²(s) по строкам источника, продолженная дрейфом до экрана) размывает карты ондуляторов и вставок
        (веер диполя ≫ пучка — без размытия); beam=False — проектная орбита, точечный пучок. Первый вызов на экран —
        дольше (карты диполей по траектории), дальше — сдвиги и свёртки (мс).
        spectrum=True — ещё и спектр в точке point (мм): у ондулятора-класса/вставки по источнику с ВКЛАДОМ ПУЧКА
        серии, если beam=True (центр/угол/ковариация — как в карте, плюс σδ из beam_end), при beam=False — по
        модельному пучку; у диполя — по траектории. Возврат dict: heatmap (Вт/мм²), extent (мм), peak, total,
        und_W (ондуляторы и вставки), bend_W, n_bend, centroid (мм), rms (мм), D, kind, illuminators, inserts,
        chains, beam {источник: что взято у пучка}[, spectrum]. Экрана нет / не посчитать — ValueError."""
        from control.screens import _sa
        scr = self._fac.screens
        names = [x.name for x in scr] if scr is not None else []
        if name not in names:
            raise ValueError(f"доска: экрана {name!r} у установки нет (есть: {', '.join(names[:8]) or 'нет'}"
                             f"{'…' if len(names) > 8 else ''})")
        if quantity not in ("power", "flux"):
            raise ValueError(f"доска: экран — quantity 'power' | 'flux', а не {quantity!r}")
        if beam and not self.last.get("averages"):
            raise ValueError("доска: карта экрана по пучку серии — нужны средние по строкам: board.compute('averages') "
                             "до серии (самописец со screen: заказывает их сам); по проектной орбите — beam=False")
        sa = _sa()
        m = self._cat.machine
        src = self._beam_at if beam else None
        gaps = {gid: float(self.value(f"undulator.{nm}.gap")) for nm, gid in self._cat.und_gid.items()}
        fields = {d: float(self.value(f"{d}.field")) for d in self._cat.dev_bends}
        if quantity == "power":
            fr = sa.series_power_map(m, name, gaps, fields, int(mesh), src, profiles=self._cat.profiles)
        else:                                               # поток: у диполя — по траектории, у ондулятора — E₁
            fr = sa.bend_view(m, name, int(mesh), "flux")
            fr = self._flux_map(name, int(mesh), point, gaps) if fr is None else dict(fr, kind="bend")
        if fr is None:
            raise ValueError(f"экран {name}: карту не построить (нет источника на машине)")
        out = {"heatmap": np.asarray(fr["S"], float), "extent": [float(e) for e in fr["extent"]],
               "mesh": int(mesh), "quantity": quantity, "kind": fr.get("kind", "bend" if "ec" in fr else "axis"),
               "D": fr.get("D"), "beam": fr.get("beam", {})}
        for k in ("peak", "total", "und_W", "bend_W", "n_bend", "illuminators", "inserts", "chains", "ec"):
            if k in fr:
                out[k] = fr[k]
        if "cu" in fr:
            out["centroid"] = [fr["cu"], fr["cv"]]
            out["rms"] = [fr.get("ru"), fr.get("rv")]
        if spectrum:
            out["spectrum"] = self._screen_spectrum(name, point, gaps, fields, beam)
        return out

    def screen_spectrum(self, name: str, point=(0.0, 0.0), beam: bool = True) -> dict:
        """Спектр в точке экрана point (мм) — то же, что даёт screen_map(..., spectrum=True), но БЕЗ карты.
        У диполя — сплошной по траектории с локальной ε_c (статический). У ондулятора-класса — гармоники по зазору
        на доске, у вставки DeviceType — по траектории её полюсов при множителе field на доске (без запасной модели).
        beam=True (по умолчанию): если в последней серии посчитаны средние по строкам (board.compute('averages') или
        самописец со screen:/spectrum:), точка считается по пучку серии — центр и угол у источника, ковариация
        изображения и σδ (beam_end); средних нет — как beam=False. beam=False: модельный пучок undulator_sr.P.
        Возврат {E_keV, flux, u_mm, v_mm, E1[, source, kind, live_beam, sxp, syp, sigE]}; экрана нет — ValueError."""
        scr = self._fac.screens
        names = [x.name for x in scr] if scr is not None else []
        if name not in names:
            raise ValueError(f"доска: экрана {name!r} у установки нет (есть: {', '.join(names[:8]) or 'нет'}"
                             f"{'…' if len(names) > 8 else ''})")
        gaps = {gid: float(self.value(f"undulator.{nm}.gap")) for nm, gid in self._cat.und_gid.items()}
        fields = {d: float(self.value(f"{d}.field")) for d in self._cat.dev_bends}
        return self._screen_spectrum(name, point, gaps, fields, beam)

    def _beam_at(self, insts, D):
        """Пучок последней серии у источника (обмотки insts): центр и угол у центра источника в осях ядра (по
        строкам на входе и выходе устройства) и ковариация изображения пучка на расстоянии D (подгонка σ²(s) по
        строкам внутри устройства, продолженная дрейфом; меньше трёх строк — без размера). None — нет строк или
        живых частиц."""
        cat = self._cat
        js = sorted({cat.j_of_iid[str(i)] for i in insts if str(i) in cat.j_of_iid})
        av = self.last.get("averages")
        if not js or not av:
            return None
        s = np.asarray(av["s"], float)
        n = len(s) - 1                                       # строка n — плоскость старта
        j0, j1 = js[0] - 1, js[-1]
        r0 = j0 if j0 >= 0 else n
        s0 = s[r0] if j0 >= 0 else 0.0
        L = float(s[j1] - s0)
        x, y = np.array(av["x"], float), np.array(av["y"], float)
        for r in (r0, j1):                                   # центр — из рамки элемента в его номинальную
            x[r], y[r] = self._nominal_xy(r, x[r], y[r])
        if not L > 0 or not np.all(np.isfinite([x[r0], x[j1], y[r0], y[j1]])):
            return None
        st = {"x": 0.5 * float(x[r0] + x[j1]), "xp": float(x[j1] - x[r0]) / L,
              "y": 0.5 * float(y[r0] + y[j1]), "yp": float(y[j1] - y[r0]) / L, "cxx": 0.0, "cyy": 0.0, "cxy": 0.0}
        rows = [r for r in range(max(j0, 0), j1 + 1)]
        if len(rows) >= 3:
            sc = 0.5 * (s0 + float(s[j1]))
            ds = s[rows] - sc
            sx, sy = np.asarray(av["sx"], float)[rows], np.asarray(av["sy"], float)[rows]
            cxy = np.asarray(av["cxy"], float)[rows]
            ok = np.isfinite(sx) & np.isfinite(sy) & np.isfinite(cxy)
            if int(ok.sum()) >= 3:
                f = lambda v: float(np.polyval(np.polyfit(ds[ok], v[ok], 2), D))
                st["cxx"] = max(f(sx ** 2), 0.0)                 # подгонка по шумным строкам: отрицательное — 0
                st["cyy"] = max(f(sy ** 2), 0.0)
                st["cxy"] = f(cxy)
        return st

    def _nominal_xy(self, j, x, y):
        """Центр пучка на строке j (выход элемента j; средние ядра — в рамке элемента, сдвинутого неточностью или
        доской) → в НОМИНАЛЬНОЙ рамке элемента: экран стоит на полу, свет летит по пространству (сдвинутый магнит
        без увода пучка пятно не двигает). Положение элемента — средние серии (results "pose"); нет — как есть."""
        pt = self.last.get("pose")
        if not pt or j >= self._cat.n_mag or not np.isfinite(x) or not np.isfinite(y):
            return x, y
        hit = np.nonzero(np.asarray(pt["rows"]) == j)[0]
        if not len(hit):
            return x, y
        import matrix_tracker as mt
        from .facility import _turn
        E = self._cat.machine.elements
        p = np.asarray(pt["pose"], float)[hit[0]]
        a0, u0, v0 = (np.asarray(w, float) for w in mt.frame(float(E.yaw[j]), float(E.pitch[j]), float(E.roll[j])))
        a1, u1, v1 = (w[0] for w in _turn(a0[None], u0[None], v0[None], p[3:4], p[4:5], p[5:6]))
        h = 0.5 * float(E.eff_length[j]) * a0                # центр → выход (номинально)
        R = lambda w: float(w @ a0) * a1 + float(w @ u0) * u1 + float(w @ v0) * v1
        q = p[0] * u0 + p[1] * v0 + p[2] * a0 + R(h) - h + float(x) * u1 + float(y) * v1   # от номинального выхода
        return float(q @ u0), float(q @ v0)

    def _flux_map(self, name, mesh, point, gaps):
        """Поток на E₁ ондулятора (интерференционная картина, control.screens) — без пучка серии."""
        from types import SimpleNamespace
        from control.screens import compute_flux
        st = SimpleNamespace(observables={}, undulators={g: SimpleNamespace(gap_mm=v) for g, v in gaps.items()})
        fr = compute_flux(name, mesh, tuple(point), st, self._cat.machine)
        if not isinstance(fr, dict) or fr.get("error") or fr.get("heatmap") is None:
            raise ValueError(f"экран {name}: {fr.get('error') if isinstance(fr, dict) else 'нет кадра'}")
        e = fr["extent"]
        return {"S": np.asarray(fr["heatmap"], float), "extent": e, "kind": "axis", "D": fr.get("D")}

    def _screen_spectrum(self, name, point, gaps, fields=None, beam=True):
        """Спектр в точке экрана (мм). У диполя — сплошной по траектории (статический). У ондулятора-класса и
        вставки DeviceType — по источнику (зазор / field на доске): при beam=True и наличии средних последней серии —
        по пучку серии (центр, угол, ковариация, σδ), иначе по модельному пучку; вставка — по траектории её полюсов."""
        from types import SimpleNamespace
        from control.screens import _sa, _spectrum_dict
        sa = _sa()
        m = self._cat.machine
        c = sa.live_context(m, name)
        if c is not None and "bend" in (c["scr"].get("mode"), c["scr"].get("kind")):
            sp = sa.bend_spectrum(m, name, float(point[0]), float(point[1]))
            return {"E_keV": np.asarray(sp["E_keV"], float).tolist(), "flux": np.asarray(sp["flux"], float).tolist(),
                    "u_mm": float(point[0]), "v_mm": float(point[1])}
        bfun, sigE = None, None
        if beam and self.last.get("averages"):
            bfun = self._beam_at
            be = self.last.get("beam_end") or {}
            std = be.get("std")
            if std is not None and len(std) > 5:
                try:
                    sigE = float(std[5])
                except (TypeError, ValueError, IndexError):
                    sigE = None
        sp = sa.series_point_spectrum(m, name, float(point[0]), float(point[1]), gaps, fields,
                                      beam=bfun, sigE=sigE, profiles=self._cat.profiles)
        if sp is not None:
            out = _spectrum_dict(sp)
            for k in ("source", "kind", "live_beam", "sxp", "syp", "sigE"):
                if k in sp:
                    out[k] = sp[k]
            return out
        from control.recorders import ScreenRecorder
        st = SimpleNamespace(observables={}, undulators={g: SimpleNamespace(gap_mm=v) for g, v in gaps.items()})
        rec = ScreenRecorder(params=name, mesh=61, point=tuple(point), machine=m)
        sp = rec.point_spectrum(float(rec._live_gap(st)))
        if sp is None:
            raise ValueError(f"экран {name}: спектр в точке {tuple(point)} не посчитать (нет модели ондулятора-"
                             f"источника)")
        return _spectrum_dict(sp)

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
