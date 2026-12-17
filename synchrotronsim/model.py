# -*- coding: utf-8 -*-
"""Модель данных SynchrotronSim — слой 1 «Установка» (docs/LIBRARY_ARCHITECTURE.md, раздел 3.3).

Объекты НЕИЗМЕНЯЕМЫ (frozen dataclass, массивы только для чтения): правка машины даёт новую машину с новым
отпечатком. Таблицы элементов хранятся ПО СТОЛБЦАМ (numpy), чтобы почти без преобразования уходить в C++.

Единицы в памяти — СИ: м, рад, Тл (mat_B), Тл/м (mat_G, mat_Gv), Тл/м² (mat_S), Тл/м³ (mat_O), с; доли вместо
процентов. Исключения по смыслу, с единицей в имени: энергия `*_mev` (МэВ — конвенция проекта), напряжение ВЧ
`rf_volt_mv` (МВ). Перевод из единиц таблиц (суффиксы `_mm`, `_mrad`, `_deg`, `_pct`) — только в `synchrotronsim.db`.

Два уровня описания магнитов:
  * `InstanceTable` — строки `lattice_configs` решётки в порядке обхода (как в БД: обмотка = строка);
  * `ElementTable`  — физические магниты: подряд идущие строки с одинаковыми x, y, z — обмотки ОДНОГО
    магнита, их mat_* складываются (так же, как `matrix_tracker.build_line` и C++ `buildLine`).
    Связь — `member_start`/`member_count` (элемент i = строки instances[member_start[i] : +member_count[i]]).

Отпечаток (`fingerprint`) — sha256 канонической кодировки содержимого (порядок важен: это порядок пучка).
В него входят строки решётки, использованные типы устройств, группы и устройства на кольце; производная
ElementTable в отпечаток не входит (она следует из строк). Исключение — склейка обмоток: она идёт по ТЕКСТУ ячеек
x, y, z (как C++), и если число обмоток магнитов не следует из ЧИСЕЛ строк («0.0» и «0.00» — разные магниты), оно
входит в отпечаток (`member_count`); у обычных таблиц отпечаток прежний.
"""
from __future__ import annotations

import hashlib
import math
import struct
from dataclasses import dataclass, field, fields
from typing import Any, List, Dict, Iterable, Optional, Tuple

import numpy as np

QP = -84.925  # q/p₀ опорной жёсткости, 1/(Тл·м) — справочно (как matrix_tracker.QP); модель хранит ПОЛЯ, не силы


# ---------------------------------------------------------------------------------------------- отпечатки
_NAN = struct.pack("<Q", 0x7FF8000000000000)


class _Hasher:
    """Каноническая кодировка для отпечатка: тип + длина + данные; NaN приводится к одному битовому образу.
    zero_sign=False — и −0,0 к +0,0 (физический отпечаток: знак нуля не физика; отпечаток документов его различает,
    чтобы записанные ревизии сверялись как прежде)."""

    def __init__(self, tag: str, zero_sign: bool = True):
        self.h = hashlib.sha256()
        self.zero_sign = bool(zero_sign)
        self.str(tag)

    def _raw(self, b: bytes):
        self.h.update(struct.pack("<Q", len(b))); self.h.update(b)

    def str(self, s: str):
        self.h.update(b"s"); self._raw(s.encode("utf-8"))

    def num(self, x: float):
        self.h.update(b"f")
        x = float(x)
        if not self.zero_sign:
            x = x + 0.0                                  # −0,0 → +0,0
        self._raw(_NAN if x != x else struct.pack("<d", x))

    def arr(self, a: np.ndarray):
        a = np.asarray(a)
        if a.dtype.kind in "fc":
            v = np.ascontiguousarray(a, "<f8").copy()
            v[np.isnan(v)] = np.nan                      # единый образ NaN (знак/полезная нагрузка не важны)
            if not self.zero_sign:
                v = v + 0.0                              # −0,0 → +0,0
            self.h.update(b"F"); self.h.update(struct.pack("<Q", v.size)); self._raw(v.tobytes())
        elif a.dtype.kind in "iub":
            self.h.update(b"I"); self._raw(np.ascontiguousarray(a, "<i8").tobytes())
        else:                                            # строки / объекты
            self.h.update(b"S"); self.h.update(struct.pack("<Q", a.size))
            for s in a.ravel():
                self.str("" if s is None else str(s))

    def obj(self, o):
        """dataclass / кортеж / словарь / скаляр — рекурсивно, поля в порядке объявления."""
        if o is None:
            self.h.update(b"N")
        elif isinstance(o, bool):
            self.h.update(b"B1" if o else b"B0")
        elif isinstance(o, (int, np.integer)):
            self.h.update(b"i"); self._raw(struct.pack("<q", int(o)))
        elif isinstance(o, (float, np.floating)):
            self.num(o)
        elif isinstance(o, str):
            self.str(o)
        elif isinstance(o, np.ndarray):
            self.arr(o)
        elif isinstance(o, dict):
            self.h.update(b"D"); self.h.update(struct.pack("<Q", len(o)))
            for k in sorted(o):
                self.str(str(k)); self.obj(o[k])
        elif isinstance(o, (tuple, list)):
            self.h.update(b"T"); self.h.update(struct.pack("<Q", len(o)))
            for v in o:
                self.obj(v)
        elif hasattr(o, "__dataclass_fields__"):
            self.str(type(o).__name__)
            for f in fields(o):
                fp = f.metadata.get("fingerprint", True)
                if fp is False:
                    continue
                v = getattr(o, f.name)
                if fp == "nondefault" and v == f.default:      # новое необязательное поле: по умолчанию — прежний отпечаток
                    continue
                self.str(f.name); self.obj(v)
        else:
            raise TypeError(f"отпечаток: неподдержанный тип {type(o).__name__}")

    def hexdigest(self) -> str:
        return self.h.hexdigest()


def fingerprint_of(tag: str, *parts, zero_sign: bool = True) -> str:
    h = _Hasher(tag, zero_sign)
    for p in parts:
        h.obj(p)
    return h.hexdigest()


def _ro(a: np.ndarray) -> np.ndarray:
    a = np.asarray(a)
    a.flags.writeable = False
    return a


class _Columns:
    """Основа столбцовой таблицы: поля — numpy-массивы одной длины, только для чтения."""
    _COLUMNS: Tuple[str, ...] = ()

    def __post_init__(self):
        n = None
        for c in self._COLUMNS:
            a = _ro(getattr(self, c))
            object.__setattr__(self, c, a)
            if n is None:
                n = len(a)
            elif len(a) != n:
                raise ValueError(f"{type(self).__name__}: столбец {c} длины {len(a)}, ожидалось {n}")

    def __len__(self):
        return len(getattr(self, self._COLUMNS[0])) if self._COLUMNS else 0

    def column_names(self):
        return self._COLUMNS

    def as_dict(self) -> Dict[str, np.ndarray]:
        return {c: getattr(self, c) for c in self._COLUMNS}


# ---------------------------------------------------------------------------------------------- решётка
@dataclass(frozen=True, eq=False)
class InstanceTable(_Columns):
    """Строки `lattice_configs` одной решётки в порядке обхода (сортировка `instance_id` как целого).

    Пустая ячейка числового столбца — NaN (в т.ч. `mat_Gv`: пусто ⇒ берётся `mat_G`; это правило применяет
    сборка ElementTable). `n_slices` пусто ⇒ 0."""
    instance_id: np.ndarray        # str
    device_type: np.ndarray        # str
    kind: np.ndarray               # str (как в таблице; пусто — тип решает element_transforms)
    x: np.ndarray                  # м
    y: np.ndarray
    z: np.ndarray
    yaw: np.ndarray                # рад
    pitch: np.ndarray
    roll: np.ndarray
    arg_val: np.ndarray            # ток/аргумент карты (для диффур-ядра)
    correct_coeff: np.ndarray
    mat_B: np.ndarray              # Тл
    mat_G: np.ndarray              # Тл/м
    mat_Gv: np.ndarray             # Тл/м (NaN ⇒ = mat_G)
    mat_S: np.ndarray              # Тл/м²
    mat_O: np.ndarray              # Тл/м³
    eff_length: np.ndarray         # м (NaN ⇒ из hardware_library)
    n_slices: np.ndarray           # int (0 ⇒ из element_transforms / настроек опыта)
    edge1: np.ndarray              # рад (как в БД: E хранится как −E .lte)
    edge2: np.ndarray
    lf1: np.ndarray                # м, длина спада поля торца L_f = 2·HGAP·FINT (0 — жёсткий край)
    lf2: np.ndarray

    _COLUMNS = ("instance_id", "device_type", "kind", "x", "y", "z", "yaw", "pitch", "roll", "arg_val",
                "correct_coeff", "mat_B", "mat_G", "mat_Gv", "mat_S", "mat_O", "eff_length", "n_slices",
                "edge1", "edge2", "lf1", "lf2")


@dataclass(frozen=True, eq=False)
class ElementTable(_Columns):
    """Физические магниты в порядке пучка (обмотки одного магнита сложены). Поля — суммы mat_* обмоток,
    геометрия и структурные метаданные — по первой обмотке, с фолбэком на тип устройства (как build_line)."""
    instance_id: np.ndarray        # str — id первой обмотки (у датчика — его sensor_id)
    device_type: np.ndarray        # str — тип первой обмотки
    kind: np.ndarray               # str — dipole/dq/quad/sext/oct/kicker/monitor/…
    x: np.ndarray                  # м, центр «ящика» (у изгиба — середина дуги)
    y: np.ndarray
    z: np.ndarray
    yaw: np.ndarray                # рад, Tait–Bryan (каждый поворот вокруг уже повёрнутой оси)
    pitch: np.ndarray
    roll: np.ndarray
    eff_length: np.ndarray         # м
    n_slices: np.ndarray           # int, срезы box-тела; 0 ⇒ настройка опыта (Settings.n_slices)
    mat_B: np.ndarray              # Тл (сумма обмоток)
    mat_G: np.ndarray              # Тл/м
    mat_Gv: np.ndarray             # Тл/м
    mat_S: np.ndarray              # Тл/м²
    mat_O: np.ndarray              # Тл/м³
    edge1: np.ndarray              # рад
    edge2: np.ndarray
    lf1: np.ndarray                # м
    lf2: np.ndarray
    member_start: np.ndarray       # int — первая строка InstanceTable
    member_count: np.ndarray       # int — число обмоток (строк)

    _COLUMNS = ("instance_id", "device_type", "kind", "x", "y", "z", "yaw", "pitch", "roll", "eff_length",
                "n_slices", "mat_B", "mat_G", "mat_Gv", "mat_S", "mat_O", "edge1", "edge2", "lf1", "lf2",
                "member_start", "member_count")

    @property
    def centers(self) -> np.ndarray:
        return np.stack([self.x, self.y, self.z], axis=1)

    def members(self, i: int) -> slice:
        s = int(self.member_start[i])
        return slice(s, s + int(self.member_count[i]))

    def index_of(self, instance_id: str) -> int:
        hit = np.nonzero(self.instance_id == str(instance_id))[0]
        if not len(hit):
            raise KeyError(f"нет элемента с instance_id={instance_id}")
        return int(hit[0])

    def where(self, kind: str) -> np.ndarray:
        """Индексы элементов данного вида."""
        return np.nonzero(self.kind == kind)[0]


# ---------------------------------------------------------------------------------------------- устройства
@dataclass(frozen=True)
class FieldMapRef:
    """Строка реестра карт поля `field_maps` (несколько карт на устройство)."""
    map_id: str
    element: str
    winding: str
    amp_turns: float               # А·витки (NaN — не задано)
    current_a: str                 # как в таблице (может быть составным: «I1=219.25»)
    excitation: str
    split: str                     # train / test
    grid: str
    material_curve: str
    raw_path: str
    bin_path: str
    source_fld: str
    note: str


@dataclass(frozen=True)
class DeviceType:
    """Тип устройства: строка `hardware_library` + `element_transforms` (+ карты `field_maps`)."""
    device_type_id: str
    active: bool
    field_type: str
    kind: str                      # из element_transforms (пусто — не задан)
    active_coeffs: str
    n_slices: int                  # из element_transforms (0 — не задан)
    eff_length: float              # м
    nominal_arg: float
    field_direction: float
    correct_coeff: float
    edge_ff: float                 # форм-фактор краевого фринджа (0 — выключен)
    edge_delta: float
    use_symmetry: bool
    synthetic: bool
    scaled_from: str
    map_raw_path: str
    map_bin_path: str
    stl_path: str
    turns_per_coil: float
    num_coils: float
    total_turns: float
    nominal_current: float         # А
    rot_x: float                   # рад (в таблице — градусы, rot_*_deg)
    rot_y: float
    rot_z: float
    notes: str = ""
    maps: Tuple[FieldMapRef, ...] = ()


# ---------------------------------------------------------------------------------------------- устройства на кольце
@dataclass(frozen=True)
class ElementGroup:
    """Жёсткая группа элементов (`element_groups`): ондулятор und_NN и т.п."""
    group_id: str
    kind: str
    pivot: Tuple[float, float, float]      # м
    yaw: float                              # рад
    pitch: float
    roll: float
    instance_ids: Tuple[str, ...]


@dataclass(frozen=True)
class Cavity:
    """ВЧ-резонатор установки (`rf_cavities`): плоскость (точка + нормаль) и доля напряжения."""
    cavity_id: str
    point: Tuple[float, float, float]       # м
    normal: Tuple[float, float, float]
    volt_share: float                       # доля
    note: str = ""
    # свои параметры (None — общие ВЧ паспорта: V·доля, φ, h): напряжение МВ, фаза °, кратность (гармонический — n·h)
    volt_mv: Optional[float] = field(default=None, metadata={"fingerprint": "nondefault"})
    phase_deg: Optional[float] = field(default=None, metadata={"fingerprint": "nondefault"})
    harmonic: Optional[float] = field(default=None, metadata={"fingerprint": "nondefault"})
    # краб-резонатор (ВЧ-дефлектор): плоскость отклонения, ° (0 — по x, 90 — по y); None — ускоряющий
    crab_deg: Optional[float] = field(default=None, metadata={"fingerprint": "nondefault"})

    @property
    def own(self) -> bool:
        return self.volt_mv is not None or self.phase_deg is not None or self.harmonic is not None


@dataclass(frozen=True)
class PulsedKicker:
    """Импульсный кикер установки (`pulsed_kickers`); удар и момент — в опыте (`kicker_timing`)."""
    kicker_id: str
    point: Tuple[float, float, float]
    normal: Tuple[float, float, float]
    shape: str
    duration: float                         # с
    rise: float                             # с
    note: str = ""


@dataclass(frozen=True)
class ApertureRule:
    """Камера элементов (`apertures`): правило match — inst:<instance_id> | <device_type_id> | kind:<kind> | *;
    форма ellipse | rect | none, полуоси и смещение центра (м; в таблице — мм). Разрешение по элементам —
    `synchrotronsim.apertures.resolve` (те же правила, что C++ readApertures)."""
    match: str
    shape: str
    ax: float                               # м
    ay: float
    dx: float = 0.0
    dy: float = 0.0
    note: str = ""


@dataclass(frozen=True)
class BpmSpec:
    """Несовершенства датчика положения (`bpm_config`)."""
    sensor_id: str
    dx: float
    dy: float
    tilt: float
    gain_x: float
    gain_y: float
    setpoint_x: float
    setpoint_y: float


@dataclass(frozen=True)
class Screen:
    """Фотонный экран (`screens`): центр, нормаль и оси плоскости; размеры и углы — в СИ."""
    screen_id: str
    source_ref: str
    source_kind: str
    center: Tuple[float, float, float]      # м
    normal: Tuple[float, float, float]
    u: Tuple[float, float, float]
    v: Tuple[float, float, float]
    width: float                            # м (в таблице width_mm)
    height: float                           # м
    mode: str
    dist: float                             # м
    extract: float                          # рад (в таблице *_mrad)
    los_h: float
    los_v: float
    tilt_h: float
    tilt_v: float
    roll: float
    offset: float = field(default=0.0, metadata={"fingerprint": "nondefault"})   # м по орбите от входа (mode orbit)


@dataclass(frozen=True)
class ErrorSigma:
    """Допуск по типу магнита (`element_errors`): σ сдвигов (м), поворотов (рад) и поля (доля)."""
    kind: str
    dx: float
    dy: float
    dz: float
    dyaw: float
    dpitch: float
    droll: float
    field_rel: float                        # доля (в таблице field_pct — проценты)


@dataclass(frozen=True)
class DriftSpec:
    """Дрейф решётки (необязательный раздел `drifts` машины; пишет Lattice.machine). Ядру не нужен — оно трекает
    фактический зазор между гранями соседних элементов (с их неточностями); дрейф хранится как ПРОЕКТНЫЙ ориентир:
    по нему решётка восстанавливается из документа такой же (имена, длины, супериоды), к нему привязываются
    устройства. Порядок дрейфов одного промежутка — порядок записей.
      name    — имя элемента (как в .lte); address — адрес в решётке (SP01.DR_01.2);
      length  — проектная длина, м; gap — промежуток машины: перед элементом ядра j (n — за последним);
      cell    — супериод ("" — вне супериодов); center — проектный центр в зале, м; yaw, pitch — направление оси, рад;
      prev, next — адреса соседних элементов решётки ("" — край линии);
      parent  — адрес исходного дрейфа чистой решётки, если это кусок, оставшийся от вставки устройства ("" — нет);
      parent_dev — тип (имя) исходного дрейфа: кусок считается его вхождением в адресах соседей;
      device  — экземпляр устройства DeviceType, внутри которого дрейф ("" — нет)."""
    name: str
    address: str
    length: float
    gap: int
    cell: str = ""
    center: Tuple[float, float, float] = (0.0, 0.0, 0.0)
    yaw: float = 0.0
    pitch: float = 0.0
    prev: str = ""
    next: str = ""
    parent: str = ""
    parent_dev: str = ""
    device: str = ""


@dataclass(frozen=True)
class MachineMeta:
    """Паспортные данные установки: таблица БД `machines` (запасной вариант — встроенные `synchrotronsim.machines`)."""
    label: str
    design_energy_mev: float
    rf_volt_mv: float
    rf_harmonic: int
    superperiods: int
    # ОТКРЫТАЯ ЛИНИЯ (порталы): старт в start_m перед первым магнитом, финиш в finish_m за последним (м). finish_m
    # None — кольцо (start_m None — старт посередине замыкающего промежутка). В отпечатке — только если заданы.
    start_m: Optional[float] = field(default=None, metadata={"fingerprint": "nondefault"})
    finish_m: Optional[float] = field(default=None, metadata={"fingerprint": "nondefault"})
    # плоскости поворота (SROT) за последним магнитом линии: крен опорной рамки финиша, рад (None — нет)
    finish_roll: Optional[float] = field(default=None, metadata={"fingerprint": "nondefault"})
    # частица пучка (synchrotronsim.particles): имя пресета («proton»), Particle или словарь {name, mass_mev, charge,
    # anomaly, spin}. Хранится канонически (particle_canon): электрон → None (отпечаток прежний), пресет → имя,
    # прочие → Particle. Ядро (ring_cpp.CppRing) берёт её отсюда, если частица не задана аргументом.
    particle: Optional[Any] = field(default=None, metadata={"fingerprint": "nondefault"})

    def __post_init__(self):
        object.__setattr__(self, "particle", particle_canon(self.particle))

    @property
    def is_line(self) -> bool:
        return self.finish_m is not None


def particle_canon(p):
    """Каноническая запись частицы паспорта: None/«»/электрон → None; пресет synchrotronsim.particles (по массе,
    заряду, аномалии и спину, имя не важно) → его имя; прочие → Particle (неизменяемый, хэшируемый)."""
    if p is None or (isinstance(p, str) and not p.strip()):
        return None
    from . import particles as _pt
    P = _pt.get(p)
    key = lambda q: (q.mass_mev, q.charge, q.anomaly, q.spin)
    if key(P) == key(_pt.ELECTRON):
        return None
    for nm in _pt.names():
        if key(_pt.get(nm)) == key(P):
            return nm
    return P


def particle_json(p):
    """Частица паспорта для таблиц/JSON: None (электрон), имя пресета или словарь Particle.as_dict()."""
    c = particle_canon(p)
    return c if c is None or isinstance(c, str) else c.as_dict()


@dataclass(frozen=True, eq=False)
class ParamTable(_Columns):
    """Параметры элементов (`element_params`: lattice_id;instance_id;key;value) — по обмоткам в порядке обхода, у
    обмотки — в порядке файла. Ключи ядра: Bs (поле соленоида, Тл), fringe (края квадруполя 0…3), C1…C6, R11…R66,
    T111…T666 (матричный элемент) — см. src/matrix_core.h Element::setParam."""
    instance_id: np.ndarray        # str
    key: np.ndarray                # str
    value: np.ndarray              # float

    _COLUMNS = ("instance_id", "key", "value")


@dataclass(frozen=True, eq=False)
class MultipoleTable(_Columns):
    """Мультиполи обмоток сверх mat_B/G/Gv/S/O (разреженно): скью-столбцы `lattice_configs` mat_Bs/Gs/Ss/Os
    (порядки 0..3) и таблица `multipoles` (любой порядок, нормальная и скью). Строки — по обмоткам в порядке
    обхода, у обмотки сначала скью-столбцы, затем строки таблицы в порядке файла (порядок сложения ядра).

    Единицы — как mat_* (поле при суррогатной энергии, Тл/мⁿ; у элемента нулевой длины — интеграл, Тл/мⁿ⁻¹).
    Конвенция MAD-X: Kₙ = QP·normal (n ≥ 1), Jₙ = QP·skew, Δpx − iΔpy = −L·Σ (Kₙ + iJₙ)(x + iy)ⁿ/n!. Нормальный
    порядок 0 значит то же, что mat_B (Δpx = +QP·normal·L, геометрию не меняет), скью порядок 0 — вертикальный
    кик Δpy = +QP·skew·L. Нормальные 1–3 складываются с mat_G (и mat_Gv)/mat_S/mat_O."""
    instance_id: np.ndarray        # str — обмотка (строка lattice_configs)
    order: np.ndarray              # int ≥ 0
    normal: np.ndarray             # Тл/мⁿ
    skew: np.ndarray               # Тл/мⁿ

    _COLUMNS = ("instance_id", "order", "normal", "skew")

    @classmethod
    def empty(cls) -> "MultipoleTable":
        return cls(instance_id=np.array([], dtype=object), order=np.array([], dtype=np.int64),
                   normal=np.array([], dtype=float), skew=np.array([], dtype=float))


def float_members(instances: InstanceTable) -> List[int]:
    """Число обмоток магнитов при склейке по ЧИСЛАМ x, y, z (правило вида — как Repository._elements: пустой kind —
    как у соседа, разные непустые — разные магниты). Сверка для отпечатка: склейка разбора идёт по тексту ячеек."""
    x, y, z = instances.x.tolist(), instances.y.tolist(), instances.z.tolist()
    kind = [str(k or "").strip() for k in instances.kind.tolist()]
    out, n, i = [], len(x), 0
    while i < n:
        j, kk = i + 1, kind[i]
        while j < n and x[j] == x[i] and y[j] == y[i] and z[j] == z[i]:
            if kind[j] and kk and kind[j] != kk:
                break
            kk = kk or kind[j]
            j += 1
        out.append(j - i)
        i = j
    return out


def element_multipoles(instances: InstanceTable, elements: ElementTable, table: Optional[MultipoleTable]):
    """Мультиполи по физическим магнитам (обмотки сложены) — CSR в единицах mat_*: (mp_ptr (n+1), mp_n, mp_s),
    элемент k — порядки 0..len−1 в mp_n/mp_s[mp_ptr[k]:mp_ptr[k+1]]. Нет мультиполей ⇒ (None, None, None).
    Порядок сложения — readLineSpec C++ (только ненулевые, обмотки по порядку, строки таблицы по порядку)."""
    if table is None or not len(table):
        return None, None, None
    by_inst: Dict[str, list] = {}
    for i, n, a, b in zip(table.instance_id, table.order, table.normal, table.skew):
        by_inst.setdefault(str(i), []).append((int(n), float(a), float(b)))
    known = set(str(i) for i in instances.instance_id)
    lost = [i for i in by_inst if i not in known]
    if lost:
        raise ValueError(f"мультиполи: instance_id {lost[:5]} нет в решётке")
    ptr, mn_all, ms_all = [0], [], []
    for k in range(len(elements)):
        mn, ms = [], []

        def add(v, n, x):
            if x != 0.0:
                if len(v) <= n:
                    v.extend([0.0] * (n + 1 - len(v)))
                v[n] += x
        for inst in instances.instance_id[elements.members(k)]:
            for n, a, b in by_inst.get(str(inst), ()):
                add(mn, n, a); add(ms, n, b)
        L = max(len(mn), len(ms))
        mn_all += mn + [0.0] * (L - len(mn)); ms_all += ms + [0.0] * (L - len(ms))
        ptr.append(len(mn_all))
    if not mn_all:
        return None, None, None
    return np.array(ptr, dtype=np.int64), np.array(mn_all, float), np.array(ms_all, float)


# ---------------------------------------------------------------------------------------------- установка
@dataclass(frozen=True)
class KickMapSpec:
    """Кик-карта ИД элемента (`kick_maps`; synchrotronsim.kickmap.KickMap): оси x (nx), y (ny), м; удары второго
    порядка kx, ky (ny·nx по строкам y), Т²·м²; первого — kx1, ky1, Т·м (пусто — нет); длина ИД (карты), м; число
    ударов по длине элемента. Кольцо ставит карту на элемент само (команда ядра KMAP)."""
    instance_id: str
    length: float
    nslice: int
    x: Tuple[float, ...]
    y: Tuple[float, ...]
    kx: Tuple[float, ...]
    ky: Tuple[float, ...]
    kx1: Tuple[float, ...] = ()
    ky1: Tuple[float, ...] = ()

    def kickmap(self):
        from .kickmap import KickMap
        sh = (len(self.y), len(self.x))
        r = lambda v: None if not len(v) else np.reshape(np.asarray(v, float), sh)
        return KickMap(self.x, self.y, r(self.kx), r(self.ky), self.length, r(self.kx1), r(self.ky1))


def undulator_sr_module():
    """Модуль undulator_sr (корень репозитория) — модель излучения ондулятора."""
    try:
        import undulator_sr
    except ImportError:
        import os
        import sys
        sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
        import undulator_sr
    return undulator_sr


def gap_law_B0(gap_mm,period, B0_ref, gap_ref, table=None) -> float:
    """Пиковое поле ондулятора B0 (Т) при зазоре gap_mm (мм) по закону типа: table — ((g, мм…), (B0, Т…)),
    монотонная кубическая интерполяция (PCHIP; вне таблицы — ValueError, без экстраполяции); без таблицы —
    экспонента B0_ref·exp(−π(g − gap_ref)/λ_u) в той же записи, что undulator_sr.B0_of_gap (бит в бит)."""
    g = float(gap_mm)
    if table:
        gs, bs = table
        if not (gs[0] <= g <= gs[-1]):
            raise ValueError(f"зазор {g:g} мм вне таблицы закона зазора [{gs[0]:g}, {gs[-1]:g}] мм")
        from scipy.interpolate import PchipInterpolator
        return float(PchipInterpolator(np.asarray(gs, float), np.asarray(bs, float), extrapolate=False)(g))
    lam_mm = float(period) * 1e3
    C = float(B0_ref) / math.exp(-math.pi * float(gap_ref) / lam_mm)
    return C * math.exp(-math.pi * g / lam_mm)


def check_gap_table(table, where: str = "") -> Tuple[Tuple[float, ...], Tuple[float, ...]]:
    """Таблица закона зазора → ((g…), (B0…)) кортежами float; зазоры строго возрастают, поле строго монотонно и > 0
    (иначе масштаб поля не обращается в зазор) — иначе ValueError."""
    try:
        gs, bs = table
        gs, bs = tuple(float(v) for v in gs), tuple(float(v) for v in bs)
    except (TypeError, ValueError):
        raise ValueError(f"{where}закон зазора таблицей — ((g, мм…), (B0, Т…))") from None
    if len(gs) != len(bs) or len(gs) < 2:
        raise ValueError(f"{where}таблица закона зазора: нужно ≥ 2 точек, зазоров и полей поровну")
    if any(b <= a for a, b in zip(gs, gs[1:])):
        raise ValueError(f"{where}таблица закона зазора: зазоры должны строго возрастать")
    d = [b - a for a, b in zip(bs, bs[1:])]
    if not (all(x < 0 for x in d) or all(x > 0 for x in d)) or min(bs) <= 0:
        raise ValueError(f"{where}таблица закона зазора: поле B0(g) должно быть > 0 и строго монотонно")
    return gs, bs


@dataclass(frozen=True)
class UndulatorTypeSpec:
    """Тип ондулятора в машине (необязательная таблица `undulator_types`; конструктор — Lattice.with_undulators):
    период λ_u, м; число периодов; поле B0_ref, Т, при опорном зазоре gap_ref, мм (при нём собраны полюса,
    BSCALE 1); энергия решётки устройства, МэВ/c (None — модель «жёсткий край»); закон зазора — таблица
    (gap_mm, gap_B0) или (пусто) экспонента; group_ids — ондуляторы этого типа (группы und_NN машины)."""
    type_id: str
    period: float
    n_periods: int
    B0_ref: float
    gap_ref: float
    energy_mev: Optional[float] = None
    gap_mm: Tuple[float, ...] = ()
    gap_B0: Tuple[float, ...] = ()
    group_ids: Tuple[str, ...] = ()

    @property
    def table(self):
        return (self.gap_mm, self.gap_B0) if self.gap_mm else None

    def B0_of_gap(self, gap_mm) -> float:
        return gap_law_B0(gap_mm, self.period, self.B0_ref, self.gap_ref, self.table)

    def params(self, energy_mev: Optional[float] = None, particle=None):
        """Параметры модели излучения этого типа — объект как undulator_sr.P (прочие поля — текущие общие P:
        ток, эмиттанс, β…): lam_u, N, L = λ_u·N, B0_ref, gap_ref, E (ГэВ — энергия машины energy_mev; None —
        общая P.E), particle — частица пучка (None — электрон); табличный закон — gap_law (g → B0) и
        gap_domain для undulator_sr.B0_of_gap."""
        import types
        usr = undulator_sr_module()
        p = types.SimpleNamespace(**{k: getattr(usr.P, k) for k in vars(usr.P)
                                     if not k.startswith("_") and k not in ("gap_law", "gap_domain")})
        p.lam_u, p.N = float(self.period), int(self.n_periods)
        p.L = float(p.lam_u) * int(p.N)
        p.B0_ref, p.gap_ref = float(self.B0_ref), float(self.gap_ref)
        if energy_mev is not None:
            p.E = float(energy_mev) / 1000.0
        p.particle = particle
        p.type_id = self.type_id
        if self.table:
            tab = self.table
            p.gap_law = lambda g, tab=tab: gap_law_B0(g, self.period, self.B0_ref, self.gap_ref, tab)
            p.gap_domain = (float(tab[0][0]), float(tab[0][-1]))
        return p


@dataclass(frozen=True, eq=False)
class Machine:
    """Установка: решётка + типы устройств + устройства на кольце. Неизменяема; см. `fingerprint`."""
    lattice_id: int
    instances: InstanceTable
    elements: ElementTable
    devices: Dict[str, DeviceType]                  # только типы, встречающиеся в решётке
    groups: Tuple[ElementGroup, ...] = ()
    cavities: Tuple[Cavity, ...] = ()
    kickers: Tuple[PulsedKicker, ...] = ()
    bpms: Tuple[BpmSpec, ...] = ()
    screens: Tuple[Screen, ...] = ()
    meta: Optional[MachineMeta] = None
    apertures: Tuple[ApertureRule, ...] = ()
    multipoles: Optional[MultipoleTable] = None     # мультиполи сверх mat_* (скью, высшие порядки); None/пусто — нет
    # ПРОЕКТНЫЙ крен обмоток относительно опорной рамки (TILT конструктора/.lte, рад; столбец lattice_configs `tilt`):
    # часть roll, которая поворачивает поле/плоскость изгиба по замыслу, а не ошибка установки. Строки трекинга
    # выдаются в опорной рамке (этот крен снимается). Столбец есть (пусть и нули) — машина знает опорную рамку 3D
    # (плоскости поворота, вертикальные изгибы); None — нет столбца (решётки БД): отпечаток прежний.
    tilts: Optional[np.ndarray] = None
    params: Optional[ParamTable] = None              # параметры элементов (соленоид, матрица, края…); None — нет
    kickmaps: Tuple[KickMapSpec, ...] = ()           # кик-карты ИД на элементах (kick_maps); () — нет
    # типы ондуляторов (undulator_types; конструктор with_undulators): параметры и закон зазора у каждого
    # ондулятора-группы; () — нет (машины БД: ручки и излучение — по общей модели undulator_sr.P)
    undulator_types: Tuple[UndulatorTypeSpec, ...] = ()
    # дрейфы решётки (Lattice.machine): проектные ориентиры с именами — ядру не нужны; () — нет (машины БД, старые
    # документы: дрейфы восстанавливаются по зазорам ядра, как прежде). В отпечаток НЕ входят: отпечаток — то, что
    # трекает ядро (машина из таблиц ≡ машина из решётки); имена дрейфов — описание для человека
    drifts: Tuple[DriftSpec, ...] = ()
    source: str = field(default="", metadata={"fingerprint": False})   # откуда загружено (папка таблиц)
    fingerprint: str = field(default="", metadata={"fingerprint": False})

    def __post_init__(self):
        object.__setattr__(self, "devices", dict(self.devices))
        if self.tilts is not None:
            t = np.asarray(self.tilts, float)
            if len(t) != len(self.instances):
                raise ValueError(f"tilts: {len(t)} значений на {len(self.instances)} обмоток")
            object.__setattr__(self, "tilts", _ro(t.copy()))      # нули — машина с опорной рамкой 3D (SROT)
        if not self.fingerprint:
            object.__setattr__(self, "fingerprint", self.compute_fingerprint())

    def compute_fingerprint(self) -> str:
        return fingerprint_of("Machine/1", *self._fingerprint_parts())

    def physics_fingerprint(self) -> str:
        """Отпечаток ФИЗИКИ машины: те же части, что fingerprint, но знак нуля не различается (−0,0 и +0,0 в полях —
        одна машина: например, нулевой градиент, умноженный на знак заряда электрона). Для сверки «та же установка»
        после записи и чтения (паспорт, снимок опыта); fingerprint — отпечаток документа (ревизии хранилища)."""
        import dataclasses
        E = getattr(self.meta, "design_energy_mev", None)
        parts = []
        for p in self._fingerprint_parts():
            if isinstance(p, tuple) and len(p) == 2 and p[0] == "undulator_types" and E is not None:
                # энергия типа не задана — значит, энергия машины (тип, прочитанный из файла, несёт её явно)
                p = (p[0], tuple(dataclasses.replace(t, energy_mev=float(E)) if t.energy_mev is None else t
                                 for t in p[1]))
            parts.append(p)
        return fingerprint_of("Machine/phys/1", *parts, zero_sign=False)

    def _fingerprint_parts(self) -> list:
        parts = [self.lattice_id, self.instances, {k: self.devices[k] for k in sorted(self.devices)}, self.groups,
                 self.cavities, self.kickers, self.bpms, self.screens, self.meta]
        if self.apertures:                          # без камер — прежний отпечаток (ревизии хранилища те же)
            parts.append(self.apertures)
        if self.multipoles is not None and len(self.multipoles):   # то же правило: без мультиполей — прежний
            parts.append(("multipoles", self.multipoles))
        if self.tilts is not None:                  # то же правило: без проектного крена — прежний
            parts.append(("tilts", np.asarray(self.tilts, float)))
        if self.params is not None and len(self.params):   # то же правило: без параметров элементов — прежний
            parts.append(("params", self.params))
        if self.kickmaps:                           # то же правило: без кик-карт — прежний
            parts.append(("kickmaps", self.kickmaps))
        if self.undulator_types:                    # то же правило: без типов ондуляторов — прежний
            parts.append(("undulator_types", self.undulator_types))
        mc =np.asarray(self.elements.member_count).tolist()
        if mc != float_members(self.instances):     # склейка обмоток не следует из чисел строк (текст x, y, z разный)
            parts.append(("members", np.asarray(mc, np.int64)))
        return parts

    def undulator_type(self, group_id: str) -> Optional[UndulatorTypeSpec]:
        """Тип ондулятора-группы group_id (und_NN) или None — машина типов не несёт (общая модель undulator_sr.P)."""
        for t in self.undulator_types:
            if str(group_id) in t.group_ids:
                return t
        return None

    def undulator_params(self, group_id: str):
        """Параметры модели излучения/закона зазора ондулятора group_id (объект как undulator_sr.P, энергия —
        паспорта машины) или None — типа нет, потребитель берёт общую модель undulator_sr.P."""
        t = self.undulator_type(group_id)
        if t is None:
            return None
        return t.params(self.meta.design_energy_mev if self.meta is not None else None,
                        self.particle if self.meta is not None else None)

    def element_param_dicts(self) -> List[Dict[str, float]]:
        """Параметры по магнитам: [{ключ: значение}] — все обмотки магнита по порядку (позже — сильнее)."""
        n = len(self.elements)
        out: List[Dict[str, float]] = [{} for _ in range(n)]
        if self.params is None or not len(self.params):
            return out
        by: Dict[str, list] = {}
        for iid, k, v in zip(self.params.instance_id, self.params.key, self.params.value):
            by.setdefault(str(iid), []).append((str(k), float(v)))
        ids = self.instances.instance_id
        for j in range(n):
            for iid in ids[self.elements.members(j)]:
                for k, v in by.get(str(iid), ()):
                    out[j][k] = v
        return out

    def element_params(self):
        """CSR параметров по магнитам для ядра: (ptr (n+1), ключи, значения) или (None, None, None) — нет."""
        if self.params is None or not len(self.params):
            return None, None, None
        ptr, keys, vals = [0], [], []
        for d in self.element_param_dicts():
            for k, v in d.items():
                keys.append(k); vals.append(v)
            ptr.append(len(keys))
        return ptr, keys, vals

    def element_tilts(self) -> np.ndarray:
        """Проектный крен по магнитам (рад; по первой обмотке): строки трекинга — в опорной рамке."""
        n = len(self.elements)
        if self.tilts is None:
            return np.zeros(n)
        t = np.asarray(self.tilts, float)
        return np.array([t[self.elements.members(j).start] for j in range(n)], float)

    def element_multipoles(self):
        """CSR мультиполей по магнитам (единицы mat_*) — `element_multipoles`; (None, None, None), если их нет."""
        return element_multipoles(self.instances, self.elements, self.multipoles)

    @property
    def n_elements(self) -> int:
        return len(self.elements)

    def kinds(self) -> Dict[str, int]:
        """Число магнитов по видам."""
        k, n = np.unique(self.elements.kind, return_counts=True)
        return {str(a): int(b) for a, b in zip(k, n)}

    def __repr__(self):
        label = self.meta.label if self.meta else "—"
        return (f"Machine(lattice={self.lattice_id}, «{label}», {len(self.elements)} магнитов из "
                f"{len(self.instances)} строк, {len(self.devices)} типов, групп {len(self.groups)}, "
                f"экранов {len(self.screens)}, fingerprint={self.fingerprint[:12]}…)")

    @property
    def particle(self):
        """Частица пучка машины (synchrotronsim.particles.Particle; паспорт без частицы — электрон)."""
        from . import particles as _pt
        return _pt.get(self.meta.particle if self.meta is not None else None)


def with_particle(machine: Machine, particle) -> Machine:
    """Та же машина с другой частицей пучка в паспорте (новый отпечаток; электрон — прежний). Та же частица — та же
    машина (тот же объект). Нужен паспорт (MachineMeta)."""
    import dataclasses
    c = particle_canon(particle)
    if machine.meta is None:
        raise ValueError(f"машина {machine.lattice_id} без паспорта — частицу задать негде")
    if c == machine.meta.particle:
        return machine
    return dataclasses.replace(machine, meta=dataclasses.replace(machine.meta, particle=c), fingerprint="")
