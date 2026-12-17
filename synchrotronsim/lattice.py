# -*- coding: utf-8 -*-
"""Конструктор решётки: загрузить из `.lte` (elegant) или набрать из элементов — и получить `Machine`.

    from synchrotronsim import lattice as lt
    line = lt.Lattice.read_lte("workspace/lte/configuration_v3_syberia/s2lattice.lte")   # линия .lte (список)
    lat = lt.Lattice("s2", line, energy_mev=3000, rf=(2.5, 75))                         # решётка из линии
    lat.closure()                       # невязка замыкания: зазор, угол
    m = lat.machine()                   # Machine — тот же разбор, что из таблиц БД (synchrotronsim.db)
    ring = ring_cpp.CppRing(machine=m)  # трекинг, оптика, отклик — как у решёток БД

    # набор руками: силы — нормированные MAD-X/elegant при проектной энергии (K1 1/м², ANGLE рад, …)
    qf = lt.Quad("QF", 0.3, k1=1.2); qd = lt.Quad("QD", 0.3, k1=-1.2)
    b = lt.Bend("B", 1.0, angle=2 * math.pi / 16)
    cell = [qf, lt.Drift(0.5), b, lt.Drift(0.5), qd, lt.Drift(0.5), b, lt.Drift(0.5)]
    lat = lt.Lattice("FODO", cell * 8, energy_mev=1000, rf=(0.5, 100))

ЭЛЕМЕНТ — `Element(name, kind, L, …)`: kind ∈ dipole, quad, sext, oct, multipole, kicker, monitor, marker, cavity,
drift. Силы и углы — в конвенции elegant/MAD-X: положительный ANGLE поворачивает вправо (+x наружу кольца),
K1 > 0 фокусирует по x, края E1/E2 — как в .lte; мультиполи любого порядка knl={n: Kₙ}, ksl={n: Jₙ} (на единицу
длины, у элемента нулевой длины — интегральные), TILT — крен вокруг оси пучка (у квадруполя TILT = π/4 даёт J₁ = −K₁,
как MAD-X). Перевод в БД (единицы mat_* при суррогатной энергии трекинга, `docs/MANUAL.md` §3): mat_B = −ANGLE/(QP·L),
mat_G = K1/QP, mat_S = K2/QP, mat_O = K3/QP, грани edge = −E, фриндж lf = 2·HGAP·FINT (`matrix_tracker.lte_fringe_lengths`),
мультиполи — таблица multipoles. Энергия влияет только на излучение и паспорт: силы нормированы.

ГЕОМЕТРИЯ — обход линии от (0, 0, 0) по оси X опорной орбитой: центр «ящика» прямого элемента — середина, у
изгиба — середина дуги, ось ящика — касательная там. Плоская решётка (ни один изгиб не повёрнут) — формулой `step`
(та же, что `lte_to_lattice.step`; таблицы прежние до бита). Изгиб с TILT ≠ 0 поворачивает плоскость изгиба вокруг
оси пучка (TILT = π/2 — вертикальный: при положительном ANGLE — вниз, как поворот на TILT вправо-изгиба), и обход идёт
в 3D: рамка (ось, поперечная, верх) переносится по дугам, поза ящика каждого элемента — x, y, z, yaw, pitch, roll в
соглашении ядра (`matrix_tracker.frame`: yaw вокруг вертикали, pitch вокруг поперечной — положительный опускает ось,
roll вокруг оси; roll включает TILT элемента). `survey()` — позы (`Pose`), `closure()` — зазор и невязка поворота
рамки. Дрейфы в Machine не входят (промежутки между гранями ядро считает само).

СБОРКА — `Lattice.tables()` строит таблицы БД (lattice_configs, element_connectivity, hardware_library,
element_transforms, rf_cavities, multipoles) и разбирает их `MemoryRepository` — Machine та же, что дала бы БД с
этими строками; `write_tables(папка)` пишет их CSV-файлами (рабочая папка для `CppRing(ws=…)` и сервера).
"""
from __future__ import annotations

import collections
import copy as _copy
import dataclasses
import hashlib
import io
import math
import os
import re
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

os.environ.setdefault("SS_SECTOR", "1")       # секторное тело изгибов у Python-эталона (как ядро C++ и response) — до matrix_tracker

from .field_profile import FieldProfile

KINDS = ("dipole", "quad", "sext", "oct", "multipole", "kicker", "monitor", "marker", "cavity", "drift", "srot",
         "solenoid", "matrix", "lens", "matter", "esep", "kickmap")
_MATRIX_KEY = re.compile(r"C[1-6]|R[1-6]{2}|T[1-6]{3}")
_LENS_KEYS = ("lens_K", "lens_sx", "lens_sy", "lens_x0", "lens_y0", "lens_prof", "lens_r1", "lens_r2", "lens_sz",
              "lens_z0", "nl_k", "nl_c", "bb6_K", "bb6_sx", "bb6_sy", "bb6_sz", "bb6_n", "bb6_phi", "bb6_bx", "bb6_by",
              "bb6_ax", "bb6_ay", "bb6_x0", "bb6_y0")
_MATTER_KEYS = ("matter_X0", "matter_t", "matter_decay", "matter_scatter", "matter_dedx", "scat_x", "scat_xp",
                "scat_y", "scat_yp", "scat_dp")
# радиационные длины X0, м (PDG «Atomic and nuclear properties of materials»; графит — плотность 2,21 г/см³)
X0_M = {"Be": 0.3528, "C": 0.1932, "Al": 0.08897, "Si": 0.0937, "Ti": 0.0356, "Fe": 0.01757, "Cu": 0.01436,
        "Ta": 0.004094, "W": 0.003504, "Au": 0.003344, "Pb": 0.005612, "kapton": 0.2857, "mylar": 0.2854,
        "air": 303.9}
_FRINGE = {False: 0, None: 0, True: 3, "entry": 1, "exit": 2, "both": 3}
NOT_MAGNETS = ("drift", "cavity", "srot")      # не становятся магнитами Machine (srot — поворот рамки, геометрия)
_NO_MERGE = ("matrix", "matter", "lens", "esep", "kickmap")   # их нельзя склеить в один магнит (действие не сумма)
TILT_SIGN = 1.0           # roll ядра = TILT_SIGN·TILT: квадруполь с TILT = π/4 ⇒ J₁ = −K₁ (сверено с MAD-X, тест)


@dataclasses.dataclass
class Element:
    """Элемент решётки (см. шапку модуля). device — тип устройства (семейство); пусто — имя элемента."""
    name: str
    kind: str
    L: float = 0.0
    angle: float = 0.0
    k1: float = 0.0
    k2: float = 0.0
    k3: float = 0.0
    k1v: Optional[float] = None            # вертикальный градиент, если поле не гармоническое (иначе = k1)
    e1: float = 0.0
    e2: float = 0.0
    lf1: float = 0.0                       # длины спада поля граней L_f = 2·HGAP·FINT, м
    lf2: float = 0.0
    tilt: float = 0.0
    knl: Dict[int, float] = dataclasses.field(default_factory=dict)
    ksl: Dict[int, float] = dataclasses.field(default_factory=dict)
    hkick: float = 0.0                     # статический кик (рад) — корректор/диполь прямого элемента
    vkick: float = 0.0
    n_slices: int = 0                      # срезы «ящика» (0 — по настройке опыта); N_SLICES .lte — в nsl_dev()
    volt_mv: float = 0.0                   # резонатор: напряжение, МВ
    phase_deg: Optional[float] = None      # резонатор: своя фаза, ° (None — общая ВЧ кольца)
    harmonic: Optional[float] = None       # резонатор: своя кратность (гармонический — n·h; None — общая)
    cav_own: bool = False                  # резонатор со своими параметрами (напряжение volt_mv — своё, не доля)
    device: str = ""
    aperture: Optional[tuple] = None       # камера: (форма ellipse|rect|none, ax, ay[, dx, dy]) — полуоси/сдвиг, м
    group: str = ""                        # группа (ондулятор): элементы с одним group — одно устройство
    sol_ks: float = 0.0                    # соленоид: KS = Bs/(Bρ) (elegant SOLE, MAD-X SOLENOID), 1/м
    fringe: int = 0                        # края квадруполя (жёсткий, Ли-Уайтинг): 1 вход, 2 выход, 3 оба (True)
    params: Dict[str, float] = dataclasses.field(default_factory=dict)   # параметры ядра как есть (матрица C/R/T…)
    crab_deg: Optional[float] = None       # краб-резонатор: плоскость отклонения, ° (0 — x, 90 — y); None — ускоряющий
    kickmap: Optional[object] = None       # кик-карта ИД (synchrotronsim.kickmap.KickMap) — вид kickmap
    kick_nslice: int = 1                   # кик-карта: число ударов по длине элемента

    def __post_init__(self):
        if self.kind not in KINDS:
            raise ValueError(f"{self.name}: вид {self.kind!r} (допустимы {', '.join(KINDS)})")
        if self.L < 0:
            raise ValueError(f"{self.name}: длина {self.L} < 0")
        self.knl = {int(n): float(v) for n, v in self.knl.items()}
        self.ksl = {int(n): float(v) for n, v in self.ksl.items()}
        if any(n < 0 for n in list(self.knl) + list(self.ksl)):
            raise ValueError(f"{self.name}: порядок мультиполя < 0")
        if isinstance(self.fringe, bool) or not isinstance(self.fringe, int):
            if self.fringe not in _FRINGE:
                raise ValueError(f"{self.name}: fringe — 0…3, True, 'entry', 'exit' или 'both'")
            self.fringe = _FRINGE[self.fringe]
        if not 0 <= self.fringe <= 3:
            raise ValueError(f"{self.name}: fringe — 0 (нет), 1 (вход), 2 (выход), 3 (оба)")
        self.params = {str(k): float(v) for k, v in self.params.items()}
        if self.kind == "solenoid" and not self.L > 0:
            raise ValueError(f"{self.name}: соленоид нулевой длины")

    @property
    def dev(self) -> str:
        return self.device or self.name


# ---------------------------------------------------------------------------------------------- фабрики
class Cell:
    """Шаблон супериода (ячейки): имя + элементы. В решётке каждое вхождение шаблона — именованный супериод, и
    элементы получают адреса «<супериод>.<тип>» (повтор типа внутри — «.<k>», с 1): SP05.QF1A, SP05.BPM.3.
    Имена вхождений — при сборке решётки, по порядку вдоль кольца: шаблон, встреченный несколько раз, — имя+номер
    (SP01…SP38, сквозь все суммы), встреченный один раз — имя без номера (INJ1); cell.named("SP_KICK") — явное
    имя одного вхождения. Запись как у списков: 19 * sp + sp_inj + [DR_01] + 19 * sp. Элементы внутри — общие объекты
    (как у списка): QF1A.k1 меняет все вхождения; отдельный экземпляр — ручкой по адресу в кольце."""

    def __init__(self, name: str, elements: Iterable[Element]):
        self.name = str(name).strip()
        if not self.name or not re.fullmatch(r"[A-Za-z_][\w\-]*", self.name):
            raise ValueError(f"имя ячейки {name!r}: буквы, цифры, _ и -, с буквы")
        self.elements = list(elements)
        for e in self.elements:
            if not isinstance(e, Element):
                raise TypeError(f"ячейка {self.name}: элементы — Element, не {type(e).__name__} (вложенные ячейки "
                                f"пока не поддержаны)")
        self.fixed: Optional[str] = None

    def named(self, name: str) -> "Cell":
        """Это же вхождение с явным именем (те же элементы)."""
        c = Cell(self.name, self.elements)
        c.fixed = Cell(name, []).name
        return c

    def __iter__(self):
        return iter(self.elements)

    def __len__(self):
        return len(self.elements)

    def __mul__(self, n):
        if not isinstance(n, int) or isinstance(n, bool) or n < 0:
            return NotImplemented
        return [self] * n

    __rmul__ = __mul__

    def __add__(self, other):
        if isinstance(other, (list, tuple)):
            return [self] + list(other)
        if isinstance(other, (Cell, Element)):
            return [self, other]
        return NotImplemented

    def __radd__(self, other):
        if isinstance(other, (list, tuple)):
            return list(other) + [self]
        if isinstance(other, Element):
            return [other, self]
        return NotImplemented

    @property
    def length(self) -> float:
        return float(sum(e.L for e in self.elements))

    def __repr__(self):
        return f"Cell({self.name!r}, {len(self.elements)} элементов, L = {self.length:.6f} м)"


CELLS_FORMAT = "synchrotronsim.cells/2"


class CellLayout:
    """Инструкция «супериоды решётки»: {имя супериода: [номер первого элемента, номер последнего]}. Номера — как у
    lattice.find() и lattice.cells(): с 0, по всем элементам решётки, дрейфы включительно; оба конца входят. Куски не
    перекрываются; элементы между кусками — вне супериодов (адреса вида QF1A[12]). Порядок записей не важен.
    Номера считает человек сам или берёт предложение lt.suggest_cells(решётка) (шаблонные имена structure_01… —
    переименуйте). Решётка по инструкции — lattice.with_cells(layout): НОВАЯ решётка, исходная не меняется; номер за
    пределами решётки — ValueError. save/load — JSON (format synchrotronsim.cells/2); note — пояснение.

        layout = lt.CellLayout({"SP01": [0, 111], "SP02": [112, 223]})
        layout.save("workspace/lte/sila26_cells.json")
        lat = lt.Lattice("x", lt.Lattice.read_lte("x.lte"), energy_mev=6000).with_cells(layout)"""
    __slots__ = ("cells", "note")

    def __init__(self, cells: Dict[str, Sequence[int]], note: str = ""):
        if not isinstance(cells, dict) or not cells:
            raise ValueError("CellLayout: супериоды — непустой словарь {имя: [первый, последний]}")
        out = {}
        for name, rng in cells.items():
            nm = Cell(name, []).name
            try:
                first, last = (int(v) for v in rng)
                bad = any(isinstance(v, bool) or int(v) != v for v in rng)
            except (TypeError, ValueError):
                raise ValueError(f"CellLayout: {nm} — [номер первого, номер последнего], а не {rng!r}") from None
            if bad or first < 0 or last < first:
                raise ValueError(f"CellLayout: {nm} — целые номера 0 ≤ первый ≤ последний, а не {list(rng)!r}")
            out[nm] = [first, last]
        order = sorted(out.items(), key=lambda kv: kv[1][0])
        for (n1, (f1, l1)), (n2, (f2, l2)) in zip(order, order[1:]):
            if f2 <= l1:
                raise ValueError(f"CellLayout: супериоды {n1} [{f1}, {l1}] и {n2} [{f2}, {l2}] перекрываются")
        object.__setattr__(self, "cells", dict(order))
        object.__setattr__(self, "note", str(note))

    def __setattr__(self, k, v):
        raise AttributeError("CellLayout неизменяем — создайте новый")

    def __getattribute__(self, k):
        v = object.__getattribute__(self, k)
        return {n: list(r) for n, r in v.items()} if k == "cells" else v

    def to_dict(self) -> dict:
        return {"cells": self.cells, "note": self.note}

    def __eq__(self, other):
        return isinstance(other, CellLayout) and self.to_dict() == other.to_dict()

    def __hash__(self):
        return hash(repr(self.to_dict()))

    def __len__(self):
        return len(self.cells)

    def __repr__(self):
        c = list(self.cells.items())
        show = ", ".join(f"{n} {r}" for n, r in c[:3]) + (f", …, {c[-1][0]} {c[-1][1]}" if len(c) > 3 else "")
        return f"CellLayout({len(c)} супериодов: {show})"

    def _apply_to(self, lattice: "Lattice") -> None:
        """Супериоды решётки — по инструкции (на месте; Lattice.with_cells вызывает на копии)."""
        if getattr(lattice, "_addr_fixed", None) is not None:
            raise ValueError("CellLayout: решётка со сдвинутым стартом (Facility(start=…)) — применяйте к чистой")
        n = len(lattice.elements)
        over = [f"{nm} [{f}, {l}]" for nm, (f, l) in self.cells.items() if l >= n]
        if over:
            raise ValueError(f"CellLayout: номера за пределами решётки (элементов {n}, последний номер {n - 1}): "
                             f"{', '.join(over[:5])}{'…' if len(over) > 5 else ''}")
        lattice._cells = [[nm, nm, f, l] for nm, (f, l) in self.cells.items()]

    def save(self, path: str) -> str:
        """JSON (format synchrotronsim.cells/2). Возврат пути."""
        import json
        path = os.fspath(path)
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        with io.open(path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write('{"format": "%s", "note": %s,\n "cells": {\n' % (CELLS_FORMAT, json.dumps(self.note, ensure_ascii=False)))
            rows = [f'  {json.dumps(nm, ensure_ascii=False)}: [{f}, {l}]' for nm, (f, l) in self.cells.items()]
            fh.write(",\n".join(rows) + "\n }\n}\n")
        return path

    @classmethod
    def load(cls, path: str) -> "CellLayout":
        import json
        with io.open(os.fspath(path), encoding="utf-8") as fh:
            d = json.load(fh)
        fmt = str(d.pop("format", ""))
        if fmt.startswith("synchrotronsim.cells/1"):
            raise ValueError(f"{path}: инструкция прежнего вида (name, n, rename) — теперь {{имя: [первый, последний]}}; "
                             f"предложение — lt.suggest_cells(решётка)")
        if not fmt.startswith("synchrotronsim.cells/"):
            raise ValueError(f"{path}: не инструкция супериодов SynchrotronSim (format {CELLS_FORMAT})")
        bad = sorted(set(d) - {"cells", "note"})
        if bad:
            raise ValueError(f"{path}: неизвестные поля {bad}")
        return cls(d.get("cells") or {}, note=d.get("note", ""))


def suggest_cells(lattice: "Lattice", prefix: str = "structure", report: bool = True) -> Dict[str, List[int]]:
    """Предложение разбиения решётки на периодические структуры — словарь {"structure_01": [первый, последний], …}
    для lt.CellLayout (номера элементов с 0, дрейфы включительно, оба конца входят). Имена шаблонные: замените на свои
    и передайте в lt.CellLayout(…). Как ищется: наибольшее N ≥ 2 кусков равной длины C/N, у которого границы не
    попадают внутрь магнитов (граница внутри дрейфа переносится в начало его прямого промежутка — склеенные дрейфы не
    мешают), больше половины кусков одинаковы по составу (тип, вид, длина, угол, силы элементов; дрейфы на краях куска
    не сравниваются — это прямой промежуток между структурами) и не меньше половины пар
    соседних кусков совпадают (чередование половинок ячейки — не период); нет такого N — то же
    по одной геометрии (вид, длина, угол; в отчёте сказано). Положение границ — в самых широких промежутках без
    магнитов (середина прямого промежутка). Кольцо начинается внутри структуры — её обрывки в начале и в конце
    остаются вне структур (отчёт). Периодичности нет — ValueError: задайте номера вручную. report — печать: N, длина
    куска, какие куски отличаются от основного состава."""
    import bisect
    import numpy as np
    els = list(lattice.elements)
    n_el = len(els)
    if n_el < 2:
        raise ValueError("suggest_cells: в решётке меньше двух элементов")
    s_in = [0.0]
    for e in els:
        s_in.append(s_in[-1] + e.L)
    C, tol = float(s_in[-1]), 1e-6
    if not C > 0:
        raise ValueError("suggest_cells: длина решётки 0")
    r = lambda v, d: round(float(v or 0.0), d)
    sig_full = [(e.dev, e.kind, r(e.L, 9), r(e.angle, 12), r(e.k1, 9), r(e.k2, 7), r(e.k3, 5)) for e in els]
    sig_geo = [(e.kind, r(e.L, 9), r(e.angle, 12)) for e in els]
    mag = [(s_in[i], s_in[i] + e.L) for i, e in enumerate(els) if e.kind != "drift" and e.L > tol]
    A = np.array([p for p, _ in mag], float)
    W = np.array([q - p for p, q in mag], float)
    lmax = float(W.max()) if len(W) else 0.0
    n_max = n_el // 2 if lmax <= 0 else min(n_el // 2, int(C / lmax))

    def allowed_gaps(Lp):
        """Фазы [0, Lp), куда граница может попасть (не внутрь магнита): [(середина, ширина)], шире — раньше."""
        if not len(A):
            return [(0.0, Lp)]
        x = A % Lp + tol                                   # внутренности магнитов по модулю Lp (векторно)
        y = x + W - 2 * tol
        keep = y > x
        x, y = x[keep], y[keep]
        wrap = y > Lp
        xs = np.concatenate([x, np.zeros(int(wrap.sum()))])
        ys = np.concatenate([np.minimum(y, Lp), y[wrap] - Lp])
        o = np.argsort(xs, kind="stable")
        xs, ys = xs[o], ys[o]
        ce = np.maximum.accumulate(ys)
        gs, ge = np.concatenate([[0.0], ce]), np.concatenate([xs, [Lp]])
        m = ge > gs
        free = [[float(p), float(q)] for p, q in zip(gs[m], ge[m])]
        if not free:
            return []
        if len(free) > 1 and free[0][0] <= 0.0 and free[-1][1] >= Lp:      # промежуток через 0 фазы — один
            last = free.pop()
            free[0] = [last[0] - Lp, free[0][1]]
        return sorted(((((x + y) / 2.0) % Lp, y - x) for x, y in free), key=lambda t: -t[1])

    def boundary(sv):
        """Номер элемента, с которого начинается структура, для границы в точке sv (внутри магнита — None)."""
        if sv >= C - tol:
            return n_el
        j = bisect.bisect_left(s_in, sv - tol)
        if j < n_el and abs(s_in[j] - sv) <= tol:
            return j                                       # стык элементов (нулевой длины — первый из них)
        i = bisect.bisect_right(s_in, sv) - 1
        if not (0 <= i < n_el) or els[i].kind != "drift":
            return None
        while i > 0 and els[i - 1].kind == "drift":       # граница внутри прямого промежутка — в его начало
            i -= 1
        return i

    found = None
    for tier, sig in (("состав", sig_full), ("геометрия", sig_geo)):
        for N in range(n_max, 1, -1):
            Lp = C / N
            for s0, width in allowed_gaps(Lp)[:3]:
                idx = []
                for k in range(N + 1):
                    sv = s0 + k * Lp
                    if sv > C + tol:
                        break
                    j = boundary(min(sv, C))
                    if j is None or (idx and j <= idx[-1]):
                        idx = None
                        break
                    idx.append(j)
                if not idx or len(idx) < 3:
                    continue
                pieces = []                                # состав куска без дрейфов по краям (промежуток —
                for x, y in zip(idx[:-1], idx[1:]):        # граница между структурами, а не их содержимое)
                    while x < y and els[x].kind == "drift":
                        x += 1
                    while y > x and els[y - 1].kind == "drift":
                        y -= 1
                    pieces.append(tuple(sig[x:y]))
                common = max(set(pieces), key=pieces.count)
                same_next = sum(p == q for p, q in zip(pieces, pieces[1:]))   # соседи совпадают — не чередование
                if pieces.count(common) * 2 > len(pieces) and same_next * 2 >= len(pieces) - 1:
                    found = (tier, N, idx, pieces, common)
                    break
            if found:
                break
        if found:
            break
    if found is None:
        raise ValueError("suggest_cells: периодичности не нашёл (нет N равных кусков с границами вне магнитов и "
                         "одинаковым составом) — задайте номера вручную: lt.CellLayout({имя: [первый, последний]})")
    tier, N, idx, pieces, common = found
    width_n = max(2, len(str(len(pieces))))
    out = {f"{prefix}_{k + 1:0{width_n}d}": [x, y - 1] for k, (x, y) in enumerate(zip(idx[:-1], idx[1:]))}
    if report:
        odd = [nm for nm, p in zip(out, pieces) if p != common]
        head, tail = idx[0], n_el - idx[-1]
        print(f"suggest_cells: {len(out)} структур (кольцо {C:.6g} м = {N} × {C / N:.6g} м); сравнение — {tier}; "
              f"одинаковых {len(out) - len(odd)}" + (f", отличаются: {', '.join(odd)}" if odd else ""))
        if head or tail:
            print(f"  решётка начинается внутри структуры: вне структур {head} элементов в начале и {tail} в конце")
    return out


def Drift(L: float, name: str = "D") -> Element:
    return Element(name, "drift", L)


def Rotate(angle: float, name: str = "SROT") -> Element:
    """Плоскость поворота (SROT MAD-X, ROTATE elegant): перпендикулярна опорной орбите, поворачивает систему
    координат опорной орбиты вокруг оси пучка на angle (рад, в смысле TILT: Rotate(ψ) + элемент + Rotate(−ψ) ≡
    элемент с tilt = ψ) для ВСЕГО, что дальше. Не магнит: без поля, длины, ошибок и шума; координаты после неё — в
    повёрнутой системе. Кольцо замыкается, только если суммарный поворот вернулся (closure)."""
    return Element(name, "srot", 0.0, tilt=float(angle))


SRot = Rotate


def Solenoid(name, L, ks, **kw) -> Element:
    """Соленоид: KS = Bs/(Bρ) (elegant SOLE, MAD-X SOLENOID), 1/м. Тело ядра — точное каноническое решение
    (жёсткий край входит сам), связывает x и y."""
    return Element(name, "solenoid", L, sol_ks=float(ks), **kw)


def Matrix(name, L=0.0, R=None, C=None, T=None, **kw) -> Element:
    """Матричный элемент (EMATRIX elegant, MATRIX MAD-X): z′ = C + R·z + Σ T_ijk z_j z_k по (x, px, y, py, δ) в
    координатах SynchrotronSim; путь +L. R — 6×6 (столбец 5 — единичный: зависимость от продольной координаты не
    поддержана), C — 6, T — 6×6×6 (полная сумма по j, k). Симплектичность — на совести задающего."""
    import numpy as np
    prm = {}
    if R is not None:
        R = np.asarray(R, float)
        for i in range(6):
            for j in range(6):
                if R[i, j] != (1.0 if i == j else 0.0):
                    prm[f"R{i + 1}{j + 1}"] = float(R[i, j])
    if C is not None:
        for i, v in enumerate(np.asarray(C, float)):
            if v:
                prm[f"C{i + 1}"] = float(v)
    if T is not None:
        T = np.asarray(T, float)
        for i, j, k in zip(*np.nonzero(T)):
            prm[f"T{i + 1}{j + 1}{k + 1}"] = float(T[i, j, k])
    return Element(name, "matrix", L, params=prm, **kw)


def GaussLens(name, K, sigma_x, sigma_y=None, x0=0.0, y0=0.0, sigma_z=0.0, z0=0.0, L=0.0, **kw) -> Element:
    """Линза-пучок с эллиптическим гауссовым профилем — общий вид встречного пучка, электронной линзы и замороженного
    пространственного заряда: Δp = −K·g(τ)·(X·I_x, Y·I_y), X = x − x0, Y = y − y0 (интеграл Бассетти–Эрскина ядра;
    круглый: Δp_r = −K·(1 − e^{−r²/2σ²})/r). K, м: > 0 фокусирует (притяжение). sigma_z > 0 — модуляция
    g(τ) = exp(−(τ − z0)²/2σz²). L > 0 — срезы дрейф·удар·дрейф. Силы из физики — synchrotronsim.lenses.
    Ручки element.<имя>.lens_K|lens_sx|lens_sy|lens_x0|lens_y0|lens_sz|lens_z0."""
    sy = sigma_x if sigma_y is None else sigma_y
    p = {"lens_K": float(K), "lens_sx": float(sigma_x), "lens_sy": float(sy)}
    for k, v in (("lens_x0", x0), ("lens_y0", y0), ("lens_sz", sigma_z), ("lens_z0", z0)):
        if v:
            p[k] = float(v)
    return Element(name, "lens", L, params=p, **kw)


def RoundLens(name, K, r2, r1=0.0, x0=0.0, y0=0.0, L=0.0, **kw) -> Element:
    """Круглая линза однородного тока: r1 = 0 — диск радиуса r2 (внутри линейная, снаружи 1/r), r1 > 0 — полое
    кольцо r1…r2 (полая электронная линза для коллимации: внутри r1 поля нет). Δp = −K·(X, Y)·f(r)/r², f — доля тока
    внутри r. K, м — как у GaussLens."""
    p = {"lens_K": float(K), "lens_prof": 2.0 if r1 else 1.0, "lens_r2": float(r2)}
    if r1:
        p["lens_r1"] = float(r1)
    for k, v in (("lens_x0", x0), ("lens_y0", y0)):
        if v:
            p[k] = float(v)
    return Element(name, "lens", L, params=p, **kw)


def BeamBeam(name, n_particles, sigma_x, sigma_y=None, energy_mev=None, x0=0.0, y0=0.0, opposing_charge=1.0,
             opposing_energy_mev=None, particle_charge=-1.0, particle=None, opposing_particle=None, **kw) -> Element:
    """Встречный пучок (слабый–сильный, 4D, тонкий удар в точке встречи): жёсткий гауссов сгусток n_particles
    частиц заряда opposing_charge (e; +1 — позитроны: притягивают электроны кольца), размеры σx, σy, центр (x0, y0).
    K = −2·r_e·q·q_o·N·(1+ββ_o)/(γβ(β+β_o)) — synchrotronsim.lenses.beam_beam_K; energy_mev — опорная энергия
    решётки (обязательна: K ∝ 1/γ). particle — частица кольца (synchrotronsim.particles; иначе электрон с зарядом
    particle_charge), opposing_particle — встречного пучка (масса и заряд). Сверено с MAD-X beambeam и elegant BEAMBEAM."""
    if energy_mev is None:
        raise ValueError(f"{name}: BeamBeam — нужна энергия решётки energy_mev (сила ∝ 1/γ)")
    from .lenses import beam_beam_K
    K = beam_beam_K(n_particles, energy_mev, opposing_charge, opposing_energy_mev, particle_charge,
                    particle=particle, opposing_particle=opposing_particle)
    return GaussLens(name, K, sigma_x, sigma_y, x0=x0, y0=y0, **kw)


def BeamBeam6D(name, n_particles, sigma_x, sigma_y, sigma_z, energy_mev=None, phi=0.0, n_slices=11, beta_x=0.0,
               beta_y=0.0, alpha_x=0.0, alpha_y=0.0, x0=0.0, y0=0.0, opposing_charge=1.0, opposing_energy_mev=None,
               particle_charge=-1.0, L=0.0, particle=None, opposing_particle=None, **kw) -> Element:
    """Встречный пучок 6D (слабый–сильный, синхро-бета Хираты): сильный гауссов сгусток n_particles частиц, σx, σy в
    точке встречи, σz; phi — половина угла пересечения в плоскости x элемента (вертикальное — tilt=π/2), рад;
    n_slices равнозарядных срезов; beta_x/beta_y — β* сильного (0 — без «песочных часов»), alpha_* — α*; x0, y0 —
    смещение сильного. Буст в рамку лобовой встречи, удары по срезам в своих точках встречи (поперечные и по энергии),
    обратный буст — симплектично. Сила — synchrotronsim.lenses.beam_beam_K; energy_mev обязательна. При phi = 0 и
    одном срезе поперечный удар ≡ BeamBeam (4D). Ручки element.<имя>.bb6_*."""
    if energy_mev is None:
        raise ValueError(f"{name}: BeamBeam6D — нужна энергия решётки energy_mev (сила ∝ 1/γ)")
    from .lenses import beam_beam_K
    K = beam_beam_K(n_particles, energy_mev, opposing_charge, opposing_energy_mev, particle_charge,
                    particle=particle, opposing_particle=opposing_particle)
    p = {"bb6_sx": float(sigma_x), "bb6_sy": float(sigma_y), "bb6_sz": float(sigma_z), "bb6_n": float(int(n_slices)),
         "bb6_K": float(K)}
    for k, v in (("bb6_phi", phi), ("bb6_bx", beta_x), ("bb6_by", beta_y), ("bb6_ax", alpha_x), ("bb6_ay", alpha_y),
                 ("bb6_x0", x0), ("bb6_y0", y0)):
        if v:
            p[k] = float(v)
    return Element(name, "lens", L, params=p, **kw)


def ElectronLens(name, L, current_a, e_energy_kev, sigma=None, sigma_x=None, sigma_y=None, r1=0.0, r2=None,
                 energy_mev=None, x0=0.0, y0=0.0, counter=True, particle_charge=-1.0, particle=None, **kw) -> Element:
    """Электронная линза: пучок электронов тока current_a (А) и энергии e_energy_kev (кэВ) на длине L, навстречу
    (counter) или попутно. Профиль: гаусс (sigma или sigma_x/sigma_y) или однородный (r2; r1 > 0 — полая линза).
    K — synchrotronsim.lenses.electron_lens_K (электроны на электронах — расталкивают, K < 0); energy_mev —
    опорная энергия решётки (обязательна). Тело — nsl срезов дрейф·удар·дрейф."""
    if energy_mev is None:
        raise ValueError(f"{name}: ElectronLens — нужна энергия решётки energy_mev")
    from .lenses import electron_lens_K
    K = electron_lens_K(current_a, L, e_energy_kev, energy_mev, counter, particle_charge, particle=particle)
    if r2 is not None:
        return RoundLens(name, K, r2, r1, x0=x0, y0=y0, L=L, **kw)
    sx = sigma_x if sigma_x is not None else sigma
    if sx is None:
        raise ValueError(f"{name}: ElectronLens — задайте профиль: sigma (sigma_x/sigma_y) или радиус r2")
    sy = sigma_y if sigma_y is not None else (sigma if sigma is not None else sx)
    return GaussLens(name, K, sx, sy, x0=x0, y0=y0, L=L, **kw)


def NonlinearLens(name, knll, cnll, L=0.0, **kw) -> Element:
    """Нелинейная линза Данилова–Нагайцева (MAD-X NLLENS, IOTA): потенциал U = Re[ζ/√(1−ζ²)·arcsin ζ], ζ = (x+iy)/c;
    Δpx = −(k/c)·Re f′(ζ), Δpy = +(k/c)·Im f′(ζ) — ≡ трекингу MAD-X до 1e-15. knll (м), cnll (м) — как у MAD-X.
    Ручки element.<имя>.nl_k|nl_c."""
    return Element(name, "lens", L, params={"nl_k": float(knll), "nl_c": float(cnll)}, **kw)


def KickMapID(name, kickmap, nslice=1, L=None, **kw) -> Element:
    """ИД кик-картой Эллома (synchrotronsim.kickmap.KickMap, Т²·м²): бесполевой элемент длины L (None — длина карты)
    с nslice ударами — ≡ pyAT IdTablePass. Карта — часть машины (таблица kick_maps, документ), кольцо ставит её само;
    удар нормируется на опорную энергию кольца (подъём энергии пересчитывает). Излучения карта не даёт."""
    km = kickmap
    return Element(name, "kickmap", float(km.L if L is None else L), kickmap=km, kick_nslice=int(nslice), **kw)


def EllipticalUndulator(name, period, n_periods, Bx0=0.0, By0=0.0, x=None, y=None, kx=0.0, ky=0.0, phase=0.0,
                        nslice=None, **kw) -> Element:
    """Эллиптический (APPLE-II, спиральный) ондулятор кик-картой: амплитуды Bx0 (вертикальная раскачка) и By0
    (горизонтальная), Тл; спад поля поперёк — kx (By-часть по x), ky (Bx-часть по y), 1/м; phase — сдвиг фазы
    частей (рад; π/2 — спиральный); сетка x, y, м (по умолчанию ±10 × ±5 мм). Карта — kickmap.elliptical_undulator
    (со спадом — связь плоскостей ∝ cos phase); фокусировка у оси: Δx′ = −L·Bx0²/(2(Bρ)²)·x, Δy′ = −L·By0²/(2(Bρ)²)·y.
    nslice — по умолчанию число периодов."""
    import numpy as np
    from .kickmap import elliptical_undulator
    L = float(period) * int(n_periods)
    x = np.linspace(-0.01, 0.01, 41) if x is None else x
    y = np.linspace(-0.005, 0.005, 21) if y is None else y
    km = elliptical_undulator(Bx0, By0, float(period), L, x, y, kx, ky, phase)
    return KickMapID(name, km, int(nslice or n_periods), **kw)


def Separator(name, L, Ex=0.0, Ey=0.0, **kw) -> Element:
    """Электростатический сепаратор (MAD-X ELSEPARATOR): однородное поперечное поле (Ex, Ey), МВ/м, в рамке элемента
    (наклон — tilt). Точное решение движения (цепная линия, края жёсткие: энергия внутри зависит от x, у выхода
    возвращается). Ручки element.<имя>.es_Ex|es_Ey."""
    if not L > 0:
        raise ValueError(f"{name}: сепаратор нулевой длины")
    p = {k: float(v) for k, v in (("es_Ex", Ex), ("es_Ey", Ey)) if v}
    return Element(name, "esep", L, params=p, **kw)


def Collimator(name, L, shape, ax, ay, dx=0.0, dy=0.0, **kw) -> Element:
    """Коллиматор (ECOL/RCOL elegant): бесполевой элемент длины L со своей камерой — ellipse | rect, полуоси (м;
    math.inf — без ограничения по оси), сдвиг центра. Потеря проверяется на входе и выходе."""
    from .apertures import SHAPES, valid
    if shape not in ("ellipse", "rect") or not valid(SHAPES[shape], ax, ay):
        raise ValueError(f"{name}: коллиматор — ellipse | rect с полуосями > 0")
    return Element(name, "marker", L, aperture=(shape, float(ax), float(ay), float(dx), float(dy)), **kw)


def Scraper(name, edge, side="+x", L=0.0, **kw) -> Element:
    """Скрепер (SCRAPER elegant): лезвие со стороны side (+x, −x, +y, −y), edge — координата края со знаком, м
    (+x: теряется x > edge; −x: x < edge). Ручка края — aperture.<имя>.edge (постоянно, set_apertures)."""
    sd = {"+x": "blade+x", "-x": "blade-x", "+y": "blade+y", "-y": "blade-y"}.get(str(side).replace("−", "-"))
    if sd is None:
        raise ValueError(f"{name}: скрепер — side +x | -x | +y | -y")
    ax, ay = (float(edge), 0.0) if sd.endswith("x") else (0.0, float(edge))
    return Element(name, "marker", L, aperture=(sd, ax, ay, 0.0, 0.0), **kw)


def Matter(name, L, X0, thickness=None, decay=True, scatter=True, dedx=None, **kw) -> Element:
    """Вещество на пути пучка (MATTER elegant): дрейф по длине L; многократное рассеяние по Хайленду/PDG
    θ0 = 13,6 МэВ/(βcp)·√(t/X0)·(1 + 0,038·ln(t/(X0β²))) с совместным распределением смещения и угла (заряд |q|);
    средняя потеря импульса p → p·exp(−t/X0) (тормозное излучение электронов; ≡ ENERGY_DECAY). X0 — радиационная
    длина, м (lt.X0_M["Al"] …) или название материала; thickness — толщина вещества (None — L). dedx — средняя
    ионизационная потеря энергии, МэВ на метр толщины (ΔE = dedx·t, Бете; > 0 — вместо экспоненты): для протонов,
    мюонов, ионов задавайте dedx или decay=False — экспонента тормозного у не-e± — ошибка сборки ядра. Рассеяние —
    случайное, действует при шуме (режим излучения quantum); потеря — всегда. Формула Хайленда точна ~11 % при
    10⁻⁵ < t/X0 < 100 (PDG). Ручки element.<имя>.matter_X0|matter_t|matter_dedx."""
    x0 = X0_M[X0] if isinstance(X0, str) else float(X0)
    p = {"matter_X0": x0}
    if thickness is not None:
        p["matter_t"] = float(thickness)
    if dedx is not None:
        p["matter_dedx"] = float(dedx)
    if not decay:
        p["matter_decay"] = 0.0
    if not scatter:
        p["matter_scatter"] = 0.0
    return Element(name, "matter", L, params=p, **kw)


def Foil(name, thickness, X0, **kw) -> Element:
    """Тонкая фольга (элемент нулевой длины): рассеяние угла и потеря импульса без смещения по длине."""
    return Matter(name, 0.0, X0, thickness=thickness, **kw)


def Scatter(name, x=0.0, xp=0.0, y=0.0, yp=0.0, dp=0.0, L=0.0, **kw) -> Element:
    """Случайные гауссовы удары (SCATTER elegant): СКО добавок к x, x′, y, y′ (м, рад) и δ — при шуме (quantum)."""
    p = {k: float(v) for k, v in (("scat_x", x), ("scat_xp", xp), ("scat_y", y), ("scat_yp", yp), ("scat_dp", dp))
         if v}
    return Element(name, "matter", L, params=p, **kw)


def Bend(name, L, angle, e1=0.0, e2=0.0, k1=0.0, k2=0.0, k3=0.0, lf1=0.0, lf2=0.0, **kw) -> Element:
    return Element(name, "dipole", L, angle=angle, e1=e1, e2=e2, k1=k1, k2=k2, k3=k3, lf1=lf1, lf2=lf2, **kw)


def Quad(name, L, k1, **kw) -> Element:
    return Element(name, "quad", L, k1=k1, **kw)


def Sext(name, L, k2, **kw) -> Element:
    return Element(name, "sext", L, k2=k2, **kw)


def Oct(name, L, k3, **kw) -> Element:
    return Element(name, "oct", L, k3=k3, **kw)


def Multipole(name, L=0.0, knl=None, ksl=None, **kw) -> Element:
    """Мультиполь любых порядков: knl={n: Kₙ}, ksl={n: Jₙ} (MAD-X; L = 0 — интегральные KₙL, JₙL)."""
    return Element(name, "multipole", L, knl=dict(knl or {}), ksl=dict(ksl or {}), **kw)


def Kicker(name, L=0.0, hkick=0.0, vkick=0.0, **kw) -> Element:
    return Element(name, "kicker", L, hkick=hkick, vkick=vkick, **kw)


def Monitor(name, L=0.0, **kw) -> Element:
    return Element(name, "monitor", L, **kw)


def Marker(name) -> Element:
    return Element(name, "marker", 0.0)


def Cavity(name, L=0.0, volt_mv=0.0, phase_deg=None, harmonic=None, own=None, **kw) -> Element:
    """ВЧ-резонатор (точка на пути). Без phase_deg/harmonic — доля общего ВЧ кольца (напряжения паспорта),
    пропорциональная volt_mv среди таких резонаторов. С phase_deg и/или harmonic (или own=True) — СВОИ параметры:
    напряжение volt_mv (МВ), фаза (°; None — общая), кратность (гармонический резонатор — n·h; None — общая) —
    ΔE = V·sin(φ + 2πh·t/C_RF), как ядро (CAV). Живая ручка — rf.<id>.volt|phase|harmonic."""
    own = (phase_deg is not None or harmonic is not None) if own is None else bool(own)
    return Element(name, "cavity", L, volt_mv=volt_mv, phase_deg=phase_deg, harmonic=harmonic, cav_own=own, **kw)


def CrabCavity(name, volt_mv, harmonic, phase_deg=0.0, plane="x", L=0.0, **kw) -> Element:
    """Краб-резонатор (ВЧ-дефлектор; RFDF elegant, CrabCavityPass pyAT), тонкий в точке пути: θ = φ + 2πh·τ/C_RF,
    поперечный удар Δp⊥ = V/(p0c)·sin θ в плоскости plane ("x", "y" или угол, °; 0 — x), продольный — по
    Панофскому–Венцелю ΔE = −V·k·x_plane·cos θ. Свои V (МВ), h, φ (°) — ручки rf.<id>.volt|phase|harmonic."""
    ang = {"x": 0.0, "y": 90.0}.get(plane, plane)
    return Element(name, "cavity", L, volt_mv=volt_mv, phase_deg=phase_deg, harmonic=harmonic, cav_own=True,
                   crab_deg=float(ang), **kw)


UND_HARD_EDGE = 8.0 / math.pi ** 2       # L'/(λ_u/2): полюс-эквивалент «жёсткий край» (∫B и ∫B² полупериода)


def undulator_poles(period, n_periods, B0, energy_mev, particle=None):
    """Углы 2N полюсов (знакопеременные; концевые решены на замыкание I1 = Σθ = 0, I2 = Σiθ = 0), длина полюса L',
    промежуток, θ_full = B0·λ_u/(π·Bρ) = 2K/γ — модель undulators/build_undulator_lte.py (как ондуляторы БД)."""
    from . import energy as _en
    brho = float(_en.brho(float(energy_mev), particle))                     # Т·м; energy_mev — p0c (как ядро)
    ell = float(period) / 2.0
    th = float(B0) * float(period) / (math.pi * brho)
    M = 2 * int(n_periods)
    if M < 4:
        raise ValueError("ондулятор: нужно хотя бы 2 периода (концевые полюса решаются на замыкание)")
    b = [((-1) ** i) * th for i in range(M)]
    s1 = sum(b[i] for i in range(1, M - 1))
    si = sum(i * b[i] for i in range(1, M - 1))
    c1 = -si / (b[M - 1] * (M - 1))
    c0 = -(c1 * b[M - 1] + s1) / b[0]
    ang = list(b)
    ang[0], ang[M - 1] = c0 * b[0], c1 * b[M - 1]
    Lp = UND_HARD_EDGE * ell
    return ang, Lp, ell - Lp, th


def Undulator(period, n_periods, B0=None, K=None, energy_mev=6000.0, name="", n_slices=1, set_model=True,
              gap_mm=None, particle=None) -> List[Element]:
    """Планарный ондулятор: 2N полюсов-диполей «жёсткий край» (L' = (8/π²)·λ_u/2, поле (π/4)·B0, грани ANGLE/2,
    концевые — на замыкание), промежутки и полупромежутки по торцам — ровно модель ондуляторов БД. Поле — B0 (Т)
    или K (K = 0,0934·B0·λ_u[мм]). energy_mev — опорная энергия решётки (угол полюса ∝ 1/Bρ).

    Полюса — типы und_UE0/und_UPM/und_UPP/und_UE1 (как в БД): ондулятор опознают все инструменты SynchrotronSim
    (ручки undulator.und_NN.gap/field, состояние зазора, экраны и рекордеры спектров/карт, шум group:und_NN);
    группа (element_groups) — und_NN по порядку вдоль решётки. Ондулятор без типа — по общей модели (ниже);
    разные типы в одной машине — UndulatorType + Lattice.with_undulators.
    set_model=True — параметры излучения и закона зазора (undulator_sr.P: λ_u, N, длина, B0 при зазоре gap_mm или
    прежнем опорном) ставятся по этому ондулятору — ОБЩИЕ на процесс (см. undulator_model)."""
    period, n_periods = float(period), int(n_periods)
    if (B0 is None) == (K is None):
        raise ValueError("ондулятор: задайте B0 (Т) или K")
    if B0 is None:
        from . import particles as pt
        q = pt.get(particle)
        B0 = float(K) / (0.0934 * period * 1e3 * abs(q.charge) / (q.mass_mev / pt.M_E_MEV))
    ang, Lp, gap, _ = undulator_poles(period, n_periods, B0, energy_mev, particle)
    M = len(ang)
    grp = name or "und"
    els: List[Element] = [Drift(gap / 2.0, "und_UDH")]           # полупромежуток на торце, промежуток между полюсами
    for i, a in enumerate(ang):
        dev = "und_UE0" if i == 0 else ("und_UE1" if i == M - 1 else ("und_UPP" if a > 0 else "und_UPM"))
        els.append(Element(dev, "dipole", Lp, angle=a, e1=a / 2.0, e2=a / 2.0, n_slices=n_slices, group=grp))
        els.append(Drift(gap, "und_UDG") if i < M - 1 else Drift(gap / 2.0, "und_UDH"))
    if set_model:
        undulator_model(period=period, n_periods=n_periods, B0=float(B0), gap_mm=gap_mm, energy_mev=energy_mev)
    return els


_NO_LAW = object()


def _usr():
    from .model import undulator_sr_module
    return undulator_sr_module()


def undulator_model(period=None, n_periods=None, B0=None, gap_mm=None, energy_mev=None, reset=False,
                    gap_law=_NO_LAW, **extra):
    """Параметры модели излучения и закона зазора ондуляторов (undulator_sr.P — ОБЩИЕ на процесс: экраны, спектры,
    тепловые карты, ручка зазора, состояние зазора опыта — для машин без типов ондуляторов; машина конструктора
    несёт тип КАЖДОГО ондулятора, и типизированные потребители берут его). B0 — поле при зазоре gap_mm (опорном;
    None — прежний опорный зазор). gap_law — (функция g → B0, (g_min, g_max) | None) или None — экспонента; не задан,
    но заданы параметры устройства — экспонента (прежний закон снимается). extra — прочие поля P (I, emit_x, kappa,
    sig_E, beta_x, beta_y, gap_min, gap_max). reset=True — вернуть параметры CPMU18 СИЛА. Возврат словаря
    текущих параметров."""
    usr = _usr()
    if not hasattr(usr, "_P_DEFAULTS"):
        usr._P_DEFAULTS = {k: v for k, v in vars(usr.P).items() if not k.startswith("_")}
    if reset:
        for k, v in usr._P_DEFAULTS.items():
            setattr(usr.P, k, v)
    dev = any(v is not None for v in (period, n_periods, B0, gap_mm))
    if reset or gap_law is not _NO_LAW or dev:
        for k in ("gap_law", "gap_domain"):
            if k in vars(usr.P):
                delattr(usr.P, k)
    if gap_law is not _NO_LAW and gap_law is not None:
        fn, dom = gap_law
        usr.P.gap_law = staticmethod(fn)
        if dom is not None:
            usr.P.gap_domain = (float(dom[0]), float(dom[1]))
    if period is not None:
        usr.P.lam_u = float(period)
    if n_periods is not None:
        usr.P.N = int(n_periods)
    if period is not None or n_periods is not None:
        usr.P.L = float(usr.P.lam_u) * int(usr.P.N)
    if B0 is not None:
        usr.P.B0_ref = float(B0)
    if gap_mm is not None:
        usr.P.gap_ref = float(gap_mm)
    if energy_mev is not None:
        usr.P.E = float(energy_mev) / 1000.0
    for k, v in extra.items():
        if not hasattr(usr.P, k):
            raise ValueError(f"undulator_model: нет параметра {k}")
        setattr(usr.P, k, v)
    return {k: getattr(usr.P, k) for k in usr._P_DEFAULTS}


_UTYPE_TAG = "! UNDULATOR_TYPE"


def _particle_text(p) -> str:
    """Частица в строку заголовка .lte (без пробелов): electron | имя пресета | JSON Particle."""
    import json
    from .model import particle_json
    v = particle_json(p)
    if v is None:
        return "electron"
    return v if isinstance(v, str) else json.dumps(v, separators=(",", ":"), ensure_ascii=False)


def _particle_parse(s):
    """Строка заголовка .lte → частица (None — электрон)."""
    import json
    if s in (None, "", "electron"):
        return None
    if isinstance(s, str) and s.startswith("{"):
        return json.loads(s)
    return s


def _profile_text(profile, base_path):
    """Ключ profile= для заголовка типа: вид (sine/hard_edge) или имя sidecar .field.json (для table)."""
    if profile is None:
        return None
    if profile.kind in ("hard_edge", "sine"):
        return profile.kind
    side = os.path.splitext(os.fspath(base_path))[0] + ".field.json"
    profile.to_json(side)
    return os.path.basename(side)


def _profile_parse(value, lte_path):
    """profile= из заголовка типа → FieldProfile (вид или путь к sidecar относительно файла типа)."""
    if value is None:
        return None
    if value in ("hard_edge", "sine"):
        return FieldProfile(value)
    p = value if os.path.isabs(value) else os.path.join(os.path.dirname(os.path.abspath(lte_path)), value)
    return FieldProfile.from_json(p)


_ULAW_TAG = "! UNDULATOR_GAP_LAW"
_UTYPE_RTOL = 1e-9          # согласие явно переданных λ_u/N/B0 с решёткой устройства (относительное)


def undulator_lattice_params(poles: Sequence[Element], energy_mev: float, name: str = "",
                             particle=None) -> Tuple[float, int, float]:
    """(λ_u, N, B0) из явной решётки ондулятора: N = число полюсов-изгибов / 2; λ_u = 2 × средний шаг между центрами
    соседних полюсов (по пути); B0 = θ·π·Bρ/λ_u, θ — средний |угол| средних полюсов (без концевых), Bρ = p/(c·e) при
    energy_mev (МэВ/c, как undulator_poles). Неравный шаг или неравные углы средних полюсов (разброс > 1e-9 отн.) —
    предупреждение: параметры модели излучения — средние."""
    import warnings
    s, cen, ang = 0.0, [], []
    for e in poles:
        if e.kind == "dipole":
            cen.append(s + 0.5 * float(e.L))
            ang.append(float(e.angle))
        s += float(e.L)
    M = len(cen)
    if M % 2:
        raise ValueError(f"{name}: в решётке ондулятора нечётное число полюсов ({M}) — N = полюсов/2 не целое")
    if M < 4:
        raise ValueError(f"{name}: нужно хотя бы 2 периода (4 полюса): средние полюса задают поле")
    step = (cen[-1] - cen[0]) / (M - 1)
    if not step > 0:
        raise ValueError(f"{name}: центры полюсов не идут по пути")
    spread = max(abs((b - a) - step) for a, b in zip(cen, cen[1:])) / step
    if spread > _UTYPE_RTOL:
        warnings.warn(f"{name}: шаг полюсов неравный (разброс {spread:.3g} отн.) — λ_u = 2 × средний шаг "
                      f"{2 * step * 1e3:.6g} мм", stacklevel=3)
    inner = [abs(a) for a in ang[1:-1]]
    th = sum(inner) / len(inner)
    if not th > 0:
        raise ValueError(f"{name}: средние полюса без угла — поле ондулятора нулевое")
    th_spread = max(abs(a - th) for a in inner) / th
    if th_spread > _UTYPE_RTOL:
        warnings.warn(f"{name}: углы средних полюсов неравные (разброс {th_spread:.3g} отн.) — B0 по среднему",
                      stacklevel=3)
    period = 2.0 * step
    from . import energy as _en
    brho = float(_en.brho(float(energy_mev), particle))
    return period, M // 2, th * math.pi * brho / period


def _undulator_orbit(poles: Sequence[Element]) -> Dict[str, Tuple[float, float, float]]:
    """Опорная траектория через решётку ондулятора (вход — по оси): {плоскость: (излом на выходе, рад; сдвиг выхода от
    входной прямой, м; размах траектории внутри, м)}. Дуги изгибов — точно (хорда 2R·sin(θ/2) под углом φ + θ/2, без
    вычитания близких косинусов); плоскость изгиба — по крену: горизонталь θ·cos(tilt), вертикаль θ·sin(tilt)."""
    out = {}
    for plane, proj in (("x", math.cos), ("y", math.sin)):
        x = phi = amp = 0.0
        for e in poles:
            Lx = float(e.L)
            th = float(e.angle) * proj(float(e.tilt or 0.0)) if e.kind == "dipole" else 0.0
            if th != 0.0:
                x += 2.0 * (Lx / th) * math.sin(0.5 * th) * math.sin(phi + 0.5 * th)
                phi += th
            else:
                x += Lx * math.sin(phi)
            amp = max(amp, abs(x))
        out[plane] = (phi, x, amp)
    return out


@dataclasses.dataclass
class UndulatorType:
    """Тип ондулятора — устройство, которое хранится ОТДЕЛЬНО от решётки и вставляется в её пустые промежутки
    (Lattice.with_undulators; в одной машине — любые типы). period — м, B0_ref — Т, gap_ref — мм.

    Модель «жёсткий край» (poles=None): period, n_periods и B0_ref задаются (UndulatorType.hard_edge — ещё и через K);
    полюса строятся при B0_ref и энергии решётки, в которую вставляются.
    Явная решётка (poles — изгибы-полюса и дрейфы, углы — при опорном поле и энергии energy_mev, МэВ/c): λ_u, N, B0
    ВЫЧИСЛЯЮТСЯ из неё (undulator_lattice_params) — задаётся только gap_ref (зазор, при котором записана решётка) и,
    при желании, закон зазора. Явно переданные period / n_periods / B0_ref принимаются (совместимость), но
    расхождение с решёткой > 1e-9 отн. — ValueError. Роли полюсов (und_UE0 / und_UPP / und_UPM / und_UE1) — по порядку
    и знаку угла, имена элементов — любые; при вставке в решётку другой энергии углы и грани × energy_mev/E.

    gap_law — закон зазора B0(g): None — экспонента B0_ref·exp(−π(g − gap_ref)/λ_u) (≡ undulator_sr); таблица
    ((g, мм…), (B0, Т…)) — монотонная интерполяция PCHIP (вне таблицы — ValueError); функция g → B0 (в файл и в
    машину не пишется — ValueError; tabulated(…) даёт табличный тип). B0(gap_ref) закона = B0_ref (1e-9 отн.;
    B0_ref не задан — берётся из закона). Зазор ондулятора — множитель поля его полюсов f(g) = B0(g)/B0_ref
    (= K(g)/K(gap_ref)), ручка undulator.<id>.gap (set_undulator_gaps) — по закону ЭТОГО типа."""
    name: str
    period: Optional[float] = None
    n_periods: Optional[int] = None
    B0_ref: Optional[float] = None
    gap_ref: float = 5.0
    poles: Optional[List[Element]] = None
    energy_mev: Optional[float] = None
    gap_law: object = None
    particle: Optional[object] = None            # частица, для которой посчитаны углы полюсов (None — электрон)
    profile: Optional[object] = None             # профиль поля источника (FieldProfile; None — модель по умолчанию)

    def __post_init__(self):
        from .model import check_gap_table
        self.profile = FieldProfile.coerce(self.profile)
        self.gap_ref = float(self.gap_ref)
        if self.gap_law is not None and not callable(self.gap_law):
            self.gap_law = check_gap_table(self.gap_law, f"{self.name}: ")
            gs = self.gap_law[0]
            if not gs[0] <= self.gap_ref <= gs[-1]:
                raise ValueError(f"{self.name}: опорный зазор {self.gap_ref:g} мм вне таблицы закона зазора")
        if self.poles is not None:
            self.poles = list(self.poles)
            if self.energy_mev is None:
                raise ValueError(f"{self.name}: для явной решётки ондулятора нужна energy_mev — при ней заданы углы")
            bad = [e.name for e in self.poles if e.kind not in ("dipole", "drift")]
            if bad:
                raise ValueError(f"{self.name}: в решётке ондулятора только изгибы и дрейфы, а есть {', '.join(bad)}")
            if sum(e.kind == "dipole" for e in self.poles) < 2:
                raise ValueError(f"{self.name}: в решётке ондулятора меньше двух полюсов")
            lam, N, B0 = undulator_lattice_params(self.poles, self.energy_mev, self.name, self.particle)
            for attr, v in (("period", lam), ("B0_ref", B0)):
                given = getattr(self, attr)
                if given is None:
                    setattr(self, attr, v)
                elif abs(float(given) - v) > _UTYPE_RTOL * abs(v):
                    raise ValueError(f"{self.name}: {attr} = {float(given)!r} расходится с решёткой устройства "
                                     f"({v!r}; отн. {abs(float(given) - v) / abs(v):.3g}) — уберите его или "
                                     f"поправьте решётку")
            if self.n_periods is None:
                self.n_periods = N
            elif int(self.n_periods) != N:
                raise ValueError(f"{self.name}: n_periods = {self.n_periods}, а в решётке {2 * N} полюсов (N = {N})")
            # выходная опорная орбита должна лежать на входной прямой: излом Σθ = 0 и сдвиг 0. Порог — округления:
            # миллионная доля угла сильнейшего полюса и размаха траектории внутри ондулятора
            import warnings
            th_max = max(abs(float(e.angle)) for e in self.poles if e.kind == "dipole")
            msg = []
            for plane, (phi, off, amp) in _undulator_orbit(self.poles).items():
                if abs(phi) > 1e-6 * th_max:
                    msg.append(f"излом по {plane} {phi:.3g} рад ({abs(phi) / th_max:.3g} угла полюса)")
                if abs(off) > 1e-6 * amp + 1e-15:
                    msg.append(f"сдвиг по {plane} {off * 1e6:.4g} мкм ({abs(off) / amp:.3g} размаха траектории внутри "
                               f"{amp * 1e6:.4g} мкм)")
            if msg:
                warnings.warn(f"{self.name}: выходная опорная орбита не коллинеарна входной — {'; '.join(msg)}; "
                              f"проверьте концевые полюса", stacklevel=3)
        else:
            if self.period is None or self.n_periods is None:
                raise ValueError(f"{self.name}: модель «жёсткий край» — задайте period и n_periods (или poles=)")
            if self.B0_ref is None:
                if self.gap_law is None:
                    raise ValueError(f"{self.name}: задайте B0_ref (или K в hard_edge, или закон зазора gap_law)")
                self.B0_ref = self._law_B0(self.gap_ref)
        self.period, self.n_periods, self.B0_ref = float(self.period), int(self.n_periods), float(self.B0_ref)
        if self.gap_law is not None:
            b = self._law_B0(self.gap_ref)
            if abs(b - self.B0_ref) > _UTYPE_RTOL * abs(self.B0_ref):
                raise ValueError(f"{self.name}: закон зазора даёт B0({self.gap_ref:g} мм) = {b!r} Т, а опорное поле "
                                 f"{self.B0_ref!r} Т — закон должен проходить через опорную точку")

    @classmethod
    def hard_edge(cls, name: str, period: float, n_periods: int, B0: Optional[float] = None,
                  K: Optional[float] = None, gap_ref: float = 5.0, gap_law=None) -> "UndulatorType":
        """Тип «жёсткий край»: поле — B0 (Т) или K (K = 0,0934·B0·λ_u[мм]) при зазоре gap_ref; ни того ни другого —
        B0 из закона зазора gap_law при gap_ref."""
        if B0 is not None and K is not None:
            raise ValueError(f"{name}: задайте B0 или K, не оба")
        if K is not None:
            B0 = float(K) / (0.0934 * float(period) * 1e3)
        return cls(name, float(period), int(n_periods), None if B0 is None else float(B0), float(gap_ref),
                   gap_law=gap_law)

    def _law_B0(self, gap_mm) -> float:
        from .model import gap_law_B0
        if callable(self.gap_law):
            return float(self.gap_law(float(gap_mm)))
        return gap_law_B0(gap_mm, self.period, self.B0_ref, self.gap_ref, self.gap_law)

    def B0_of_gap(self, gap_mm) -> float:
        """Пиковое поле, Т, при зазоре gap_mm, мм, по закону типа."""
        return self._law_B0(gap_mm)

    def scale(self, gap_mm) -> float:
        """Множитель поля полюсов при зазоре gap_mm: K(g)/K(gap_ref) (BSCALE ручки undulator.<id>.gap)."""
        K = lambda b: 0.0934 * b * (self.period * 1e3)
        return K(self.B0_of_gap(gap_mm)) / K(self.B0_of_gap(self.gap_ref))

    def gap_of_scale(self, f: float) -> float:
        """Зазор, мм, с множителем поля f (обратное scale; бисекция по области закона)."""
        from .response import _gap_from_scale
        lo, hi = (self.gap_law[0][0], self.gap_law[0][-1]) if self.table else (1.0, 200.0)
        return _gap_from_scale(float(f), self.scale, lo, hi, ref=self.gap_ref)

    @property
    def table(self):
        """Табличный закон зазора ((g…), (B0…)) или None (экспонента / функция)."""
        return self.gap_law if (self.gap_law is not None and not callable(self.gap_law)) else None

    def tabulated(self, gaps_mm: Sequence[float]) -> "UndulatorType":
        """Копия типа с табличным законом: функция gap_law (или экспонента), снятая в зазорах gaps_mm (мм) и в
        опорном зазоре gap_ref (таблица проходит через опорную точку)."""
        gs = tuple(sorted({float(g) for g in gaps_mm} | {self.gap_ref}))
        return dataclasses.replace(self, gap_law=(gs, tuple(self.B0_of_gap(g) for g in gs)))

    def spec(self, group_ids: Sequence[str] = ()):
        """Тип для машины (model.UndulatorTypeSpec): параметры, энергия решётки устройства, табличный закон."""
        from .model import UndulatorTypeSpec
        if callable(self.gap_law):
            raise ValueError(f"{self.name}: закон зазора-функция не сохраняется в машину/файл — задайте таблицей "
                             f"(UndulatorType.tabulated(зазоры))")
        tab = self.table or ((), ())
        return UndulatorTypeSpec(self.name, self.period, self.n_periods, self.B0_ref, self.gap_ref,
                                 None if self.energy_mev is None else float(self.energy_mev),
                                 tuple(tab[0]), tuple(tab[1]), tuple(str(g) for g in group_ids))

    @classmethod
    def from_spec(cls, spec) -> "UndulatorType":
        """Тип из машины (UndulatorTypeSpec) — модель «жёсткий край» с теми же параметрами и законом."""
        return cls(spec.type_id, spec.period, spec.n_periods, spec.B0_ref, spec.gap_ref, energy_mev=spec.energy_mev,
                   gap_law=spec.table)

    @property
    def length(self) -> float:
        """Длина устройства (полюса с промежутками), м."""
        if self.poles is not None:
            return float(sum(e.L for e in self.poles))
        return float(self.period) * int(self.n_periods)

    @property
    def K_ref(self) -> float:
        from . import particles as pt
        q = pt.get(self.particle)
        return (0.0934 * float(self.B0_ref) * float(self.period) * 1e3
                * abs(q.charge) / (q.mass_mev / pt.M_E_MEV))

    def rigidity_factor(self, energy_mev: float, particle=None) -> float:
        """Множитель углов полюсов при переносе типа в решётку с опорой (energy_mev, particle): Bρ_типа/Bρ_решётки
        со знаком заряда (поле магнитов то же) — как у DeviceType."""
        from . import energy as en, particles as pt
        q_t = pt.get(self.particle).charge
        q_l = pt.get(particle).charge
        f = en.brho(self.energy_mev or float(energy_mev), self.particle) / en.brho(float(energy_mev), particle)
        return float(f) if q_t * q_l > 0 else -float(f)

    def set_model(self, energy_mev: float) -> None:
        """Общая модель undulator_sr.P по этому типу (прежний путь «один тип на процесс»)."""
        undulator_model(period=self.period, n_periods=self.n_periods, B0=float(self.B0_ref), gap_mm=self.gap_ref,
                        energy_mev=energy_mev, gap_law=self._model_law())

    def _model_law(self):
        if self.gap_law is None:
            return None
        return (lambda g: self._law_B0(g)), (self.table[0][0], self.table[0][-1]) if self.table else None

    def elements(self, energy_mev: float, group: str = "", set_model: bool = True,
                 dev_suffix: str = "", particle=None) -> List[Element]:
        """Полюса и промежутки устройства при опорном поле и энергии решётки energy_mev — новые объекты (свои у
        каждого вставленного ондулятора); group — имя ондулятора. set_model — поставить ОБЩУЮ модель
        undulator_sr.P по типу (прежний путь; with_undulators с несколькими типами её не трогает). dev_suffix —
        хвост типа устройства полюсов (und_UPP_2…: второй тип ондулятора в машине — свои длины полюсов; семейство
        machines.family то же, und_UPP, — инструменты опознают полюса). particle — частица решётки (None —
        электрон/частица типа); углы полюсов пересчитываются по Bρ, поле магнитов то же."""
        if self.poles is None:
            els = Undulator(self.period, self.n_periods, B0=self.B0_ref, energy_mev=energy_mev,
                            name=group or self.name, gap_mm=self.gap_ref, set_model=False, particle=particle)
            if set_model:
                self.set_model(energy_mev)
            if dev_suffix:
                els = [dataclasses.replace(e, device=e.dev + dev_suffix) if e.kind == "dipole" else e for e in els]
            return els
        if set_model:
            self.set_model(energy_mev)
        f = self.rigidity_factor(energy_mev, particle)
        dip = [k for k, e in enumerate(self.poles) if e.kind == "dipole"]
        out = []
        for k, e in enumerate(self.poles):
            if e.kind == "drift":
                out.append(dataclasses.replace(e))
                continue
            a = e.angle * f
            role = ("und_UE0" if k == dip[0] else "und_UE1" if k == dip[-1]
                    else "und_UPP" if a > 0 else "und_UPM")
            out.append(dataclasses.replace(e, angle=a, e1=e.e1 * f, e2=e.e2 * f, device=role + dev_suffix,
                                           group=group or self.name))
        return out

    def to_lte(self, path: str, energy_mev: Optional[float] = None) -> str:
        """Файл устройства .lte: линия полюсов при опорном поле и энергии energy_mev (по умолчанию — энергия явной
        решётки, иначе 6000 МэВ/c; годна для elegant), строка параметров типа в шапке и, у табличного закона
        зазора, строка «! UNDULATOR_GAP_LAW gap_mm=… B0_T=…» (_from_lte). Закон-функция — ValueError."""
        if callable(self.gap_law):
            raise ValueError(f"{self.name}: закон зазора-функция в файл не записывается — задайте таблицей "
                             f"(UndulatorType.tabulated(зазоры))")
        E = float(energy_mev if energy_mev is not None else (self.energy_mev or 6000.0))
        tag = (f"{_UTYPE_TAG} name={self.name} period={float(self.period)!r} n_periods={int(self.n_periods)} "
               f"B0_ref={float(self.B0_ref)!r} gap_ref={float(self.gap_ref)!r} energy_mev={E!r}")
        from .model import particle_json
        if particle_json(self.particle) is not None:
            tag += f" particle={_particle_text(self.particle)}"
        ptxt = _profile_text(self.profile, path)
        if ptxt is not None:
            tag += f" profile={ptxt}"
        info = (f"! ондулятор {self.name}: λ_u = {self.period * 1e3:g} мм, N = {self.n_periods}, L = {self.length:g} м, "
                f"B0 = {self.B0_ref:g} Т при зазоре {self.gap_ref:g} мм (K = {self.K_ref:.4g}); зазор — множитель "
                f"поля полюсов K(g)/K({self.gap_ref:g} мм), в линию не входит")
        head = [tag]
        if self.table:
            j = lambda v: ",".join(repr(float(x)) for x in v)
            head.append(f"{_ULAW_TAG} gap_mm={j(self.table[0])} B0_T={j(self.table[1])}")
        lat = Lattice(self.name, self.elements(E, set_model=False, particle=self.particle), energy_mev=E, line=True)
        return lat.to_lte(path, line=re.sub(r"[^A-Za-z0-9_]", "_", self.name).upper(), header=head + [info])

    @classmethod
    def from_lte(cls, path: str) -> "UndulatorType":
        """Тип ондулятора из файла устройства, записанного to_lte: параметры — из строки UNDULATOR_TYPE шапки,
        закон зазора — из строки UNDULATOR_GAP_LAW (нет — экспонента), решётка устройства — из линии файла."""
        kv, law = None, None
        with io.open(path, encoding="utf-8", errors="replace") as fh:
            for ln in fh:
                if ln.startswith(_UTYPE_TAG) and kv is None:
                    kv = dict(re.findall(r"(\w+)=(\S+)", ln[len(_UTYPE_TAG):]))
                elif ln.startswith(_ULAW_TAG):
                    d = dict(re.findall(r"(\w+)=(\S+)", ln[len(_ULAW_TAG):]))
                    law = tuple(tuple(float(x) for x in d[c].split(",")) for c in ("gap_mm", "B0_T"))
        if kv is None:
            raise ValueError(f"{path}: нет строки «{_UTYPE_TAG} …» — это не файл устройства UndulatorType.to_lte")
        E = float(kv.get("energy_mev", 6000.0))
        part = _particle_parse(kv.get("particle"))
        dev = _from_lte(path, energy_mev=E)
        return cls(kv["name"], float(kv["period"]), int(kv["n_periods"]), float(kv["B0_ref"]),
                   float(kv.get("gap_ref", 5.0)), poles=list(dev.elements), energy_mev=E, gap_law=law,
                   particle=part, profile=_profile_parse(kv.get("profile"), path))


def _read_placements(path: str) -> List[dict]:
    """Манифест ондуляторов (CSV «;», десятичная запятая или точка; строки с «#» — комментарии):
    name;[type;]at;offset_m;gap_mm[;on]
      name     — имя ондулятора (в машине ондуляторы нумеруются по порядку вдоль кольца: und_01, und_02…;
                 Lattice.with_undulators хранит соответствие имя → номер);
      type     — имя типа (UndulatorType.name); у манифеста группы (UndulatorGroup) колонки нет — тип у группы;
      at       — ориентир: адрес дрейфа чистой решётки (SP02.DR_01.1; устройство может заходить в соседние дрейфы
                 того же пустого участка) или start; устаревшая колонка straight (id S01… из Lattice.straights())
                 тоже читается;
      offset_m — центр устройства от входа дрейфа-ориентира по ходу пучка, м (может быть отрицательным), или
                 center — середина этого дрейфа (пусто — тоже center);
      gap_mm   — зазор, мм (пусто — опорный зазор типа);
      on       — 1 установлен / 0 нет (по умолчанию 1)."""
    import csv
    with io.open(path, encoding="utf-8-sig") as fh:
        rows = [r for r in csv.reader(fh, delimiter=";") if r and r[0].strip() and not r[0].lstrip().startswith("#")]
    if not rows:
        return []
    head = [h.strip().lower() for h in rows[0]]
    col = "at" if "at" in head else "straight"           # straight — устаревшее имя колонки (номер промежутка)
    miss = [h for h in ("name", col, "offset_m") if h not in head]
    if miss:
        raise ValueError(f"{path}: нет колонок {', '.join(miss)} (нужны name;[type;]at;offset_m;gap_mm[;on])")
    out = []
    for r in rows[1:]:
        d = {h: (r[i].strip() if i < len(r) else "") for i, h in enumerate(head)}
        num = lambda v: float(v.replace(",", "."))
        out.append(dict(name=d["name"], type=d.get("type") or None, at=d[col],
                        offset=("center" if d["offset_m"].lower() in ("", "center", "центр") else num(d["offset_m"])),
                        gap=(num(d["gap_mm"]) if d.get("gap_mm") else None),
                        on=(d.get("on", "1") or "1").strip() not in ("0", "нет", "no", "false")))
    return out


def _write_placements(path: str, placements: Sequence[dict], header: Sequence[str] = ()) -> str:
    """Манифест ондуляторов в CSV (обратное _read_placements): name;[type;]at;offset_m;gap_mm;on (type — если
    задан у записей; манифест группы — без него), разделитель «;»,
    десятичная запятая (открывается в Excel; read_placements читает и запятую, и точку). header — строки-комментарии
    в начало файла («# …»). Возврат пути."""
    num = lambda v: repr(float(v)).replace(".", ",")
    lines = [h if h.startswith("#") else "# " + h for h in header]
    rows = [_norm_row(p, _UND_KEYS, "ондулятор") for p in placements]
    typed = any(p.get("type") for p in rows)            # манифест группы (UndulatorGroup.save) — без колонки type
    lines.append("name;type;at;offset_m;gap_mm;on" if typed else "name;at;offset_m;gap_mm;on")
    for p in rows:
        off = p.get("offset", "center")
        gap = p.get("gap")
        lines.append(";".join([str(p["name"])] + ([str(p["type"])] if typed else []) + [str(p["at"]),
                               "center" if off == "center" else num(off),
                               "" if gap is None else num(gap), "1" if p.get("on", True) else "0"]))
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with io.open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    return path


_CTYPE_TAG = "! CAVITY_TYPE"
_C_LIGHT = 299792458.0


def _rev_path(length: float, energy_mev: float, particle=None) -> float:
    """Путь света за оборот опорной частицы c·T0, м: у e± — периметр (соглашение β = 1, как from_lte и ядро),
    у прочих — C/β0 (β0 при импульсе energy_mev = p0c)."""
    from .particles import get as _get_particle
    P = _get_particle(particle)
    if P.is_electron:
        return float(length)
    E = float(energy_mev)
    return float(length) / (E / math.sqrt(E ** 2 + P.mass_mev ** 2))


@dataclasses.dataclass
class CavityType:
    """Тип ВЧ-резонатора — устройство, которое хранится ОТДЕЛЬНО от решётки и вставляется в её дрейфы
    (Lattice.with_devices). L — длина, м (на пути занимает L; ядро бьёт в центре, как тонкий резонатор).
    Частота — одно из трёх (или ничего — кратность общего ВЧ кольца):
      harmonic — кратность h (гармонический резонатор — n·h основной, своим числом);
      freq_mhz — частота, МГц: кратность считается при вставке h = round(f·C/(β0·c)) по длине решётки и частице
                 (как from_lte для RFCA; у e± β0 = 1);
      order    — гармоника основной ВЧ: h = order·h_осн (h_осн — общий ВЧ решётки).
    volt_mv — напряжение по умолчанию, МВ (манифест может задать своё).
    kind — как резонатор действует на частицу (один и тот же тип годится для обоих: опыт переигрывается сменой одного
      kind, остальные аргументы остаются):
      "sine" (по умолчанию) — настоящий: ΔE = |q|·V·sin(φ + 2πh·t/C_RF), синхротронные колебания; delta не действует;
      "ideal" — идеальный: после него у частицы δ = delta (Δp/p0; 0 — проектный импульс), какой бы она ни прилетела
        (потери возмещены, синхротронных колебаний нет); частота, напряжение (и V, φ из манифеста) хранятся, но не
        действуют.
    Ядро пока ведёт один режим ВЧ на кольцо: настоящие и идеальные вместе — ValueError (cavity_mode)."""
    name: str
    L: float = 0.0
    harmonic: Optional[float] = None
    freq_mhz: Optional[float] = None
    order: Optional[int] = None
    volt_mv: Optional[float] = None
    kind: str = "sine"
    delta: float = 0.0

    def __post_init__(self):
        self.name = str(self.name).strip()
        if not self.name:
            raise ValueError("тип резонатора без имени")
        self.L = float(self.L)
        if self.L < 0:
            raise ValueError(f"{self.name}: длина {self.L} < 0")
        given = [k for k in ("harmonic", "freq_mhz", "order") if getattr(self, k) is not None]
        if len(given) > 1:
            raise ValueError(f"{self.name}: задайте одно из harmonic / freq_mhz / order, а заданы {', '.join(given)}")
        if self.harmonic is not None:
            self.harmonic = float(self.harmonic)
            if not self.harmonic > 0:
                raise ValueError(f"{self.name}: кратность {self.harmonic} ≤ 0")
        if self.freq_mhz is not None:
            self.freq_mhz = float(self.freq_mhz)
            if not self.freq_mhz > 0:
                raise ValueError(f"{self.name}: частота {self.freq_mhz} МГц ≤ 0")
        if self.order is not None:
            if int(self.order) != self.order or int(self.order) < 1:
                raise ValueError(f"{self.name}: order — целое ≥ 1 (гармоника основной ВЧ), а не {self.order!r}")
            self.order = int(self.order)
        if self.volt_mv is not None:
            self.volt_mv = float(self.volt_mv)
        self.kind = str(self.kind).strip().lower()
        if self.kind not in CAVITY_KINDS:
            raise ValueError(f"{self.name}: kind — {' | '.join(CAVITY_KINDS)}, а не {self.kind!r}")
        if isinstance(self.delta, bool) or not math.isfinite(float(self.delta)):
            raise ValueError(f"{self.name}: delta — конечное число, а не {self.delta!r}")
        self.delta = float(self.delta)       # у настоящего хранится, не действует (как V и частота у идеального)

    @property
    def length(self) -> float:
        return self.L

    def harmonic_in(self, length: float, energy_mev: float, particle=None,
                    h_main: Optional[float] = None) -> Optional[float]:
        """Кратность резонатора в решётке длиной length, м, при импульсе energy_mev и частице; h_main — кратность
        основной ВЧ (для order). None — тип частоты не задаёт (кратность общего ВЧ кольца). У идеального — 1
        (кратность ему не нужна: δ после него задана)."""
        if self.kind == "ideal":
            return 1.0
        if self.harmonic is not None:
            return self.harmonic
        if self.freq_mhz is not None:
            return float(round(self.freq_mhz * 1e6 * _rev_path(length, energy_mev, particle) / _C_LIGHT))
        if self.order is not None:
            if h_main is None:
                raise ValueError(f"{self.name}: order = {self.order} — гармоника основной ВЧ, а у решётки нет ВЧ "
                                 f"(Lattice.rf) и нет долей общего ВЧ с кратностью")
            return float(self.order * float(h_main))
        return None

    def to_lte(self, path: str, energy_mev: float = 6000.0, length: Optional[float] = None, particle=None) -> str:
        """Файл устройства .lte: строка параметров типа «! CAVITY_TYPE …» в шапке и линия из одного RFCA (VOLT —
        напряжение типа, PHASE не пишется). FREQ: freq_mhz — как есть; harmonic/order — только при заданной длине
        кольца length, м (f = h·β0c/C при энергии energy_mev и частице), иначе FREQ нет (истина — строка типа).
        Возврат пути."""
        r = lambda v: repr(float(v))
        kv = [f"name={self.name}", f"L={r(self.L)}"]
        for k in ("harmonic", "freq_mhz", "order", "volt_mv"):
            v = getattr(self, k)
            if v is not None:
                kv.append(f"{k}={v!r}" if k == "order" else f"{k}={r(v)}")
        if self.kind != "sine":
            kv.append(f"kind={self.kind}")
        if self.kind != "sine" or self.delta != 0.0:
            kv.append(f"delta={r(self.delta)}")
        freq = None
        if self.freq_mhz is not None:
            freq = self.freq_mhz * 1e6
        elif self.harmonic is not None and length:
            freq = self.harmonic * _C_LIGHT / _rev_path(length, energy_mev, particle)
        nm = re.sub(r"[^A-Za-z0-9_]", "_", self.name).upper() or "RF"
        body = [f"{nm}: RFCA, L={r(self.L)}, VOLT={r((self.volt_mv or 0.0) * 1e6)}"]
        if freq is not None:
            body[0] += f", FREQ={r(freq)}"
        what = (f"идеальный: δ после него = {self.delta:g} (частота и напряжение не действуют)" if self.kind == "ideal" else
                f"кратность h = {self.harmonic:g}" if self.harmonic is not None else
                f"частота {self.freq_mhz:g} МГц (кратность — при вставке)" if self.freq_mhz is not None else
                f"гармоника {self.order} основной ВЧ" if self.order is not None else "кратность общего ВЧ кольца")
        head = [f"{_CTYPE_TAG} " + " ".join(kv),
                f"! резонатор {self.name}: L = {self.L:g} м, {what}; напряжение по умолчанию "
                f"{'—' if self.volt_mv is None else f'{self.volt_mv:g} МВ'}; фаза — у места установки (манифест)",
                f"! записан SynchrotronSim (CavityType.to_lte); p0c = {float(energy_mev):g} МэВ/c"]
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        with io.open(path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("\n".join(head + body + [f"{nm}_LINE: LINE=({nm})"]) + "\n")
        return path

    @classmethod
    def from_lte(cls, path: str) -> "CavityType":
        """Тип резонатора из СВОЕГО файла (CavityType.to_lte): параметры — из строки CAVITY_TYPE. Чужой .lte (RFCA без
        строки типа) — ValueError: параметры чужого резонатора задаются в коде (lt.CavityType(имя, L, freq_mhz=…,
        volt_mv=…))."""
        kv = None
        with io.open(path, encoding="utf-8", errors="replace") as fh:
            for ln in fh:
                if ln.startswith(_CTYPE_TAG):
                    kv = dict(re.findall(r"(\w+)=(\S+)", ln[len(_CTYPE_TAG):]))
                    break
        elems, _, order = _parse_lte(path)
        rfca = [(nm, p) for nm, p in elems.items() if p.get("type") in ("RFCA", "RFCW", "RFCAVITY")]
        if kv is not None:
            t = cls(kv["name"], float(kv.get("L", 0.0)),
                    harmonic=float(kv["harmonic"]) if "harmonic" in kv else None,
                    freq_mhz=float(kv["freq_mhz"]) if "freq_mhz" in kv else None,
                    order=int(kv["order"]) if "order" in kv else None,
                    volt_mv=float(kv["volt_mv"]) if "volt_mv" in kv else None,
                    kind=kv.get("kind", "sine"), delta=float(kv.get("delta", 0.0)))
            if rfca and abs(float(rfca[0][1].get("L", 0.0) or 0.0) - t.L) > 1e-12 * max(1.0, t.L):
                raise ValueError(f"{path}: длина RFCA {rfca[0][0]} расходится со строкой типа (L = {t.L!r})")
            return t
        raise ValueError(f"{path}: нет строки «{_CTYPE_TAG} …» — это не файл типа резонатора; чужой резонатор задайте "
                         f"в коде: lt.CavityType(имя, L, freq_mhz=… | harmonic=…, volt_mv=…)")


def _read_cavity_placements(path: str) -> List[dict]:
    """Манифест резонаторов (CSV «;», десятичная запятая или точка; строки с «#» — комментарии):
    name;type;at;offset_m;volt_mv;phase_deg;on
      name      — имя резонатора = его id в машине (ручки rf.<name>.volt|phase|harmonic);
      type      — имя типа (CavityType.name);
      at        — ориентир: адрес дрейфа чистой решётки (SP05.DR_20, DR_20[3] — Lattice.find, ровно один дрейф;
                  резонатор может заходить в соседние дрейфы того же пустого участка) или start (пусто — тоже) —
                  вход резонатора ровно в s = 0; устаревшее — id промежутка (S05 — Lattice.straights);
      offset_m  — центр резонатора от входа ориентира по ходу пучка, м (может быть отрицательным), или center
                  (середина дрейфа); пусто — center, а для start — L/2 (вход в s = 0);
      volt_mv   — напряжение, МВ (пусто — напряжение типа);
      phase_deg — пусто — резонатор — доля общего ВЧ кольца (фаза общая); задана — свои параметры (V, φ, h);
      on        — 1 установлен / 0 нет (по умолчанию 1).
    Возврат [{name, type, at, offset, volt, phase, on}] (offset None — по умолчанию места)."""
    import csv
    with io.open(path, encoding="utf-8-sig") as fh:
        rows = [r for r in csv.reader(fh, delimiter=";") if r and r[0].strip() and not r[0].lstrip().startswith("#")]
    if not rows:
        return []
    head = [h.strip().lower() for h in rows[0]]
    miss = [h for h in ("name",) if h not in head]
    if miss:
        raise ValueError(f"{path}: нет колонок {', '.join(miss)} (нужны name;[type;]at;offset_m;volt_mv;phase_deg;on)")
    num = lambda v: float(v.replace(",", "."))
    out = []
    for r in rows[1:]:
        d = {h: (r[i].strip() if i < len(r) else "") for i, h in enumerate(head)}
        off = d.get("offset_m", "")
        out.append(dict(name=d["name"], type=d.get("type") or None, at=(d.get("at", "") or "start"),
                        offset=(None if off == "" else "center" if off.lower() in ("center", "центр") else num(off)),
                        volt=(num(d["volt_mv"]) if d.get("volt_mv") else None),
                        phase=(num(d["phase_deg"]) if d.get("phase_deg") else None),
                        on=(d.get("on", "1") or "1").strip() not in ("0", "нет", "no", "false")))
    return out


CAVITY_KINDS = ("sine", "ideal")


def cavity_mode(rows, types) -> Tuple[Optional[str], float]:
    """Режим ВЧ по включённым резонаторам (записи манифеста rows, типы {имя: CavityType}): (None | "sine" | "ideal",
    delta идеальных). Ядро пока ведёт один режим ВЧ на кольцо: настоящие и идеальные вместе, идеальные с разными
    delta — ValueError. Напряжение и фаза манифеста у идеального хранятся и не действуют (как у типа)."""
    by = {}
    for p in rows:
        if not p.get("on", True):
            continue
        t = types[p["type"]]
        by.setdefault(t.kind, []).append((p["name"], t))
    if not by:
        return None, 0.0
    if len(by) > 1:
        lst = "; ".join(f"{k}: {', '.join(n for n, _ in v)}" for k, v in by.items())
        raise ValueError(f"резонаторы: настоящие (kind='sine') и идеальные (kind='ideal') вместе ({lst}) — ядро пока "
                         f"ведёт один режим ВЧ на кольцо")
    kind = next(iter(by))
    if kind == "ideal":
        ds = sorted({t.delta for _, t in by["ideal"]})
        if len(ds) > 1:
            raise ValueError(f"идеальные резонаторы с разными delta {ds} — ядро пока ведёт одно δ на кольцо")
        return "ideal", ds[0]
    return "sine", 0.0


_CAV_KEYS = {"name": "name", "type": "type", "at": "at", "offset": "offset", "offset_m": "offset", "volt": "volt",
             "volt_mv": "volt", "phase": "phase", "phase_deg": "phase", "on": "on"}
_UND_KEYS = {"name": "name", "type": "type", "at": "at", "straight": "at", "offset": "offset", "offset_m": "offset",
             "gap": "gap", "gap_mm": "gap", "on": "on"}


def _norm_row(p: dict, keys: dict, what: str) -> dict:
    """Запись манифеста к внутренним ключам (принимаются и имена колонок файла: volt_mv, phase_deg, offset_m, gap_mm);
    неизвестный ключ — ValueError (опечатка не должна молча пропадать)."""
    out = {}
    for k, v in dict(p).items():
        if k not in keys:
            raise ValueError(f"{what} {p.get('name', '?')}: неизвестный ключ {k!r} (допустимы: "
                             f"{', '.join(sorted(keys))})")
        if keys[k] in out and out[keys[k]] != v:
            raise ValueError(f"{what} {p.get('name', '?')}: ключ {keys[k]} задан дважды по-разному")
        out[keys[k]] = v
    return out


def _write_cavity_placements(path: str, placements: Sequence[dict], header: Sequence[str] = ()) -> str:
    """Манифест резонаторов в CSV (обратное _read_cavity_placements): name;type;at;offset_m;volt_mv;phase_deg;on,
    «;», десятичная запятая. header — строки-комментарии в начало файла. Возврат пути."""
    num = lambda v: repr(float(v)).replace(".", ",")
    lines = [h if h.startswith("#") else "# " + h for h in header]
    rows = [_norm_row(p, _CAV_KEYS, "резонатор") for p in placements]
    typed = any(p.get("type") for p in rows)            # манифест группы (CavityGroup.save) — без колонки type
    lines.append("name;type;at;offset_m;volt_mv;phase_deg;on" if typed else "name;at;offset_m;volt_mv;phase_deg;on")
    for p in rows:
        off, v, ph = p.get("offset"), p.get("volt"), p.get("phase")
        lines.append(";".join([str(p["name"])] + ([str(p["type"])] if typed else []) + [str(p.get("at") or "start"),
                               "" if off is None else "center" if off == "center" else num(off),
                               "" if v is None else num(v), "" if ph is None else num(ph),
                               "1" if p.get("on", True) else "0"]))
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with io.open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    return path


class GapLaw:
    """Закон зазора ондулятора отдельным объектом: пиковое поле B0(g), Т, по зазору g, мм, и множитель поля полюсов
    scale(g) = K(g)/K(gap_ref) — то, что ставит ручка зазора UndulatorType (undulator.<имя>.gap). Для ондулятора-вставки
    (DeviceType из полюсов) зазор — это ручка доски <экземпляр>.field = law.scale(зазор):
        law = lt.GapLaw(period=0.018, B0_ref=1.1, gap_ref=5.0)              # экспонента B0_ref·exp(−π(g−g_ref)/λu)
        law = lt.GapLaw(0.018, 1.1, 5.0, table=((4, 5, 8, 12), (1.25, 1.1, 0.8, 0.5)))   # таблица (PCHIP)
        law = lt.GapLaw.of(cpmu)                                           # тот же закон, что у UndulatorType
        board.request("U05.field", law.scale(8.0))                         # зазор 8 мм
    law(g) ≡ law.scale(g); law.gap(f) — обратное (бисекция по области закона). Свой закон — любая функция зазор →
    множитель: board.request("U05.field", my_law(g))."""

    def __init__(self, period: float, B0_ref: float, gap_ref: float, table=None):
        from .model import check_gap_table
        self.period, self.B0_ref, self.gap_ref = float(period), float(B0_ref), float(gap_ref)
        if not (self.period > 0 and self.B0_ref > 0 and self.gap_ref > 0):
            raise ValueError("GapLaw: period, B0_ref, gap_ref > 0")
        self.table = None
        if table is not None:
            gs, bs = check_gap_table(table, "GapLaw: ")
            if not gs[0] <= self.gap_ref <= gs[-1]:
                raise ValueError(f"GapLaw: опорный зазор {self.gap_ref:g} мм вне таблицы закона зазора")
            self.table = (gs, bs)

    @classmethod
    def of(cls, undulator_type) -> "GapLaw":
        """Закон зазора типа ондулятора (UndulatorType): тот же B0(g) и множитель поля."""
        t = undulator_type
        if callable(t.gap_law):
            raise ValueError(f"{t.name}: закон зазора-функция — снимите таблицей (UndulatorType.tabulated(зазоры)) "
                             f"или передайте свою функцию на доску сами")
        return cls(t.period, t.B0_ref, t.gap_ref, t.table)

    def B0(self, gap_mm) -> float:
        """Пиковое поле, Т, при зазоре gap_mm, мм."""
        from .model import gap_law_B0
        return gap_law_B0(gap_mm, self.period, self.B0_ref, self.gap_ref, self.table)

    def scale(self, gap_mm) -> float:
        """Множитель поля полюсов при зазоре gap_mm: K(g)/K(gap_ref) (как UndulatorType.scale)."""
        K = lambda b: 0.0934 * b * (self.period * 1e3)
        return K(self.B0(gap_mm)) / K(self.B0(self.gap_ref))

    __call__ = scale

    def gap(self, f: float) -> float:
        """Зазор, мм, при множителе поля f (обратное scale)."""
        from .response import _gap_from_scale
        lo, hi = (self.table[0][0], self.table[0][-1]) if self.table else (1.0, 200.0)
        return _gap_from_scale(float(f), self.scale, lo, hi, ref=self.gap_ref)

    def __repr__(self):
        law = f"таблица {len(self.table[0])} точек" if self.table else "экспонента"
        return f"GapLaw(λu = {self.period * 1e3:g} мм, B0 = {self.B0_ref:g} Т при {self.gap_ref:g} мм; {law})"


_DTYPE_TAG = "! DEVICE_TYPE"
_DEV_NAME = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")


def _device_axis_check(elements: Sequence[Element], name: str) -> None:
    """Опорная орбита на выходе устройства коллинеарна входной: выход — на продолжении входной оси, направление то
    же, рамка без крена. Допуск — округления: миллионная доля сильнейшего угла (изгиб, поворот рамки) и размаха
    опорной траектории внутри устройства. Нарушение — ValueError с числами."""
    import numpy as np
    lat = Lattice(name, list(elements), energy_mev=6000.0, line=True)
    poses, P, (a, _u, up) = lat._walk()
    th = max([abs(float(e.angle)) for e in elements if e.kind == "dipole"]
             + [abs(float(e.tilt)) for e in elements if e.kind == "srot"] + [0.0])
    amp = max([math.hypot(float(p.center[1]), float(p.center[2])) for p in poses] + [0.0])
    tol_a, tol_x = 1e-6 * th + 1e-14, 1e-6 * amp + 1e-14
    a, up, P = np.asarray(a, float), np.asarray(up, float), np.asarray(P, float)
    turn = math.atan2(float(np.linalg.norm(np.cross(a, [1.0, 0.0, 0.0]))), float(a[0]))
    roll = math.atan2(math.hypot(float(up[0]), float(up[1])), float(up[2]))
    off = math.hypot(float(P[1]), float(P[2]))
    bad = []
    if turn > tol_a:
        bad.append(f"выход повёрнут на {turn:.3e} рад")
    if roll > tol_a:
        bad.append(f"рамка выхода с креном {roll:.3e} рад")
    if off > tol_x:
        bad.append(f"выход смещён от входной оси на {off:.3e} м")
    if bad:
        raise ValueError(f"устройство {name}: выходная опорная орбита не коллинеарна входной — {'; '.join(bad)} "
                         f"(размах траектории внутри {amp:.3e} м, сильнейший угол {th:.3e} рад); устройство ставится "
                         f"в прямой дрейф и обязано вернуть орбиту на его ось")


class DeviceType:
    """Устройство из произвольных элементов — тип, который хранится ОТДЕЛЬНО от решётки и вставляется в её дрейфы
    (Lattice.with_devices; установка — Facility(devices=DeviceSet([DeviceGroup(тип, места)]))): линзы, секступоли,
    корректоры, датчики, изгибы (шикана, полюса ондулятора) и дрейфы между ними — что угодно, кроме резонаторов (они —
    CavityType). Тип строится из УЧАСТКА решётки — объекта lt.Lattice, разомкнутой линии (прочитанной из .lte или
    .ssmachine, собранной в коде):
        segment = lt.Lattice("CPMU18", lt.Lattice.read_lte("cpmu18.lte"), energy_mev=ref.p0c_mev, particle=ref.particle)
        cpmu_insert = lt.DeviceType("CPMU18_INS", segment, field=1.0)
    Условие: выходная опорная орбита коллинеарна входной (на продолжении входной оси, то же направление, без крена
    рамки; допуск — округления), иначе ValueError.
      опора — энергия (p0c) и частица участка: при них записаны нормированные силы и углы (k1 = G/Bρ, θ = B·L/Bρ). В
        решётке с другой опорой они пересчитываются множителем Bρ_типа/Bρ_решётки (знак — по зарядам): поле магнитов
        то же — как у ондуляторов;
      field — начальный множитель поля изгибов (1 — как записано; экземпляр может задать свой; на доске — ручка
        <экземпляр>.field, тем же способом, что зазор ондулятора).
    В решётке у каждого экземпляра свои копии элементов: тип в машине — <тип>_<имя элемента> (семейство всех
    экземпляров), адрес — <экземпляр>.<имя элемента> (повтор имени — .<k>): ручки, неточности, find — по нему
    (L1.QX.k1). Свой файл типа — to_lte/from_lte (участок + опора и field в шапке)."""

    def __init__(self, name: str, segment: "Lattice", field: float = 1.0, profile=None):
        self.name = str(name).strip()
        if not _DEV_NAME.fullmatch(self.name):
            raise ValueError(f"DeviceType: имя {self.name!r} — буквы, цифры, _ (с буквы)")
        if not isinstance(segment, Lattice):
            raise TypeError(f"DeviceType {self.name}: участок — lt.Lattice (разомкнутая линия: Lattice(имя, элементы "
                            f"или Lattice.read_lte(путь), energy_mev=…, particle=…)), а не {type(segment).__name__}")
        if not segment.elements:
            raise ValueError(f"DeviceType {self.name}: в участке нет элементов")
        if not segment.is_line():
            raise ValueError(f"DeviceType {self.name}: участок {segment.name} — кольцо, а нужна разомкнутая линия")
        self.elements = [_copy.deepcopy(e) for e in segment.elements]   # тип не зависит от дальнейших правок участка
        self.energy_mev = float(segment.energy_mev)
        self.particle = segment._particle
        cav = [e.name for e in self.elements if e.kind == "cavity"]
        if cav:
            raise ValueError(f"DeviceType {self.name}: резонаторы {cav} — отдельным типом CavityType (CavityGroup)")
        self.field = _field_value(field, f"DeviceType {self.name}")
        self.profile = FieldProfile.coerce(profile)           # профиль поля источника (None — жёсткий край)
        if self.field != 1.0 and not self.has_bends:
            raise ValueError(f"DeviceType {self.name}: field — множитель поля изгибов, а изгибов в устройстве нет")
        _device_axis_check(self.elements, self.name)

    def segment(self) -> "Lattice":
        """Участок типа — новая решётка (разомкнутая линия) из копий его элементов, с опорой типа."""
        return Lattice(self.name, [_copy.deepcopy(e) for e in self.elements], energy_mev=self.energy_mev,
                       particle=self.particle, line=True)

    def _sig(self) -> str:
        """Отпечаток содержимого (кэш установки): элементы, опора, field, профиль поля источника."""
        return repr((self.name, [repr(e) for e in self.elements], self.energy_mev, repr(self.particle), self.field,
                     None if self.profile is None else (self.profile.kind, self.profile.key())))

    @property
    def length(self) -> float:
        return float(sum(float(e.L) for e in self.elements))

    @property
    def has_bends(self) -> bool:
        return any(e.kind == "dipole" for e in self.elements)

    def rigidity_factor(self, energy_mev: float, particle=None) -> float:
        """Множитель нормированных сил при вставке в решётку с опорой (energy_mev, particle): Bρ_типа/Bρ_решётки, знак —
        по зарядам (поле магнитов то же)."""
        from . import energy as en, particles as pt
        q_t, q_l = pt.get(self.particle).charge, pt.get(particle).charge
        f = en.brho(self.energy_mev, self.particle) / en.brho(float(energy_mev), particle)
        return f if q_t * q_l > 0 else -f

    def instance_elements(self, instance: str, energy_mev: Optional[float] = None, particle=None) -> List[Element]:
        """Элементы экземпляра instance — свои копии: тип <тип>_<имя> (у дрейфов — имя), метка экземпляра. Решётка
        с опорой (energy_mev, particle), отличной от опоры типа, — силы и углы ×Bρ_типа/Bρ_решётки (поле то же)."""
        f = 1.0 if energy_mev is None else self.rigidity_factor(energy_mev, particle)
        out = []
        for e in self.elements:
            c = _copy.deepcopy(e)
            if f != 1.0:
                _scale_strengths(c, f)
            if c.kind != "drift":
                c.device = f"{self.name}_{e.dev}"
            c._device, c._device_type = str(instance), self.name
            c.group = ""                                   # метка ондулятора (UndulatorType) вставке не нужна
            out.append(c)
        return out

    def to_lte(self, path: str) -> str:
        """Свой файл типа .lte: строка «! DEVICE_TYPE name=… energy_mev=… particle=… field=…» в шапке и линия <ИМЯ>
        из элементов участка (годна и для elegant, где элементы представимы). Возврат пути."""
        import json
        from .model import particle_json
        pj = particle_json(self.particle)
        kv = [f"name={self.name}", f"line={self.name.upper()}", f"length={self.length!r}", f"field={self.field!r}",
              f"energy_mev={self.energy_mev!r}",
              f"particle={'electron' if pj is None else pj if isinstance(pj, str) else json.dumps(pj, separators=(',', ':'))}"]
        ptxt = _profile_text(self.profile, os.fspath(path))
        if ptxt is not None:
            kv.append(f"profile={ptxt}")
        info = (f"! устройство {self.name}: {len(self.elements)} элементов, L = {self.length:g} м; вставка в дрейф — "
                f"DeviceGroup(тип, места); силы и углы — при p0c = {self.energy_mev:g} МэВ/c (в решётке с другой опорой — "
                f"пересчёт, поле то же)")
        return self.segment().to_lte(os.fspath(path), line=self.name.upper(), header=[_DTYPE_TAG + " " + " ".join(kv),
                                                                                      info])

    @classmethod
    def from_lte(cls, path: str, profile=None) -> "DeviceType":
        """Тип из СВОЕГО файла (DeviceType.to_lte): имя, линия, опора, field и profile — из строки «! DEVICE_TYPE».
        Чужой .lte — участком: lt.DeviceType(имя, lt.Lattice(имя, lt.Lattice.read_lte(путь), energy_mev=…, particle=…)).
        profile — явно задать/заменить профиль поля источника (None — из заголовка типа)."""
        import json
        kv = None
        with io.open(os.fspath(path), encoding="utf-8", errors="replace") as fh:
            for ln in fh:
                if ln.startswith(_DTYPE_TAG):
                    kv = dict(re.findall(r"(\w+)=(\S+)", ln[len(_DTYPE_TAG):]))
                    break
        if kv is None:
            raise ValueError(f"{path}: нет строки «{_DTYPE_TAG} …» — это не файл типа устройства; чужой .lte — участком: "
                             f"lt.DeviceType(имя, lt.Lattice(имя, lt.Lattice.read_lte(путь), energy_mev=…, particle=…))")
        if "energy_mev" not in kv:
            raise ValueError(f"{path}: в строке «{_DTYPE_TAG}» нет опоры (energy_mev) — пересохраните тип (to_lte)")
        p = kv.get("particle", "electron")
        part = None if p == "electron" else (json.loads(p) if p.startswith("{") else p)
        seg = _from_lte(os.fspath(path), line=kv.get("line", kv["name"].upper()), energy_mev=float(kv["energy_mev"]),
                       particle=part)
        prof = FieldProfile.coerce(profile) if profile is not None else _profile_parse(kv.get("profile"), path)
        return cls(kv["name"], seg, field=float(kv.get("field", 1.0)), profile=prof)

    def __repr__(self):
        kinds = collections.Counter(e.kind for e in self.elements)
        ref = f"; опора p0c = {self.energy_mev:g} МэВ/c"
        fld = "" if self.field == 1.0 else f"; field = {self.field:g}"
        return (f"DeviceType({self.name}: {len(self.elements)} эл., L = {self.length:.6g} м — "
                + ", ".join(f"{k} {n}" for k, n in sorted(kinds.items())) + ref + fld + ")")


def _field_value(v, who: str) -> float:
    if isinstance(v, bool) or not math.isfinite(float(v)):
        raise ValueError(f"{who}: field — конечное число (множитель поля изгибов), а не {v!r}")
    return float(v)


def _scale_strengths(e: Element, f: float) -> None:
    """Нормированные силы элемента ×f (другая жёсткость пучка при том же поле): углы и грани изгибов, k1…k3, k1v,
    мультиполи knl/ksl, кики, соленоид."""
    if e.kind == "dipole":
        e.angle, e.e1, e.e2 = e.angle * f, e.e1 * f, e.e2 * f
    for a in ("k1", "k2", "k3", "hkick", "vkick", "sol_ks"):
        v = getattr(e, a, None)
        if v:
            setattr(e, a, v * f)
    if getattr(e, "k1v", None) is not None:
        e.k1v = e.k1v * f
    e.knl = {n: v * f for n, v in (e.knl or {}).items()}
    e.ksl = {n: v * f for n, v in (e.ksl or {}).items()}


_DEV_KEYS = {"name": "name", "type": "type", "at": "at", "offset": "offset", "offset_m": "offset", "field": "field",
             "on": "on"}


def _read_device_placements(path: str) -> List[dict]:
    """Манифест устройств DeviceType (CSV «;», десятичная запятая или точка; «#» — комментарий): name;[type;]at;
    offset_m;[field;]on — имя экземпляра, тип (у манифеста группы колонки нет), ориентир (адрес дрейфа чистой решётки
    или start), центр устройства от входа ориентира, м (или center — середина дрейфа; пусто — center), начальный
    множитель поля изгибов (пусто или нет колонки — у типа), 1/0."""
    import csv
    with io.open(path, encoding="utf-8-sig") as fh:
        rows = [r for r in csv.reader(fh, delimiter=";") if r and r[0].strip() and not r[0].lstrip().startswith("#")]
    if not rows:
        return []
    head = [h.strip().lower() for h in rows[0]]
    miss = [h for h in ("name", "at") if h not in head]
    if miss:
        raise ValueError(f"{path}: нет колонок {', '.join(miss)} (нужны name;[type;]at;offset_m;on)")
    num = lambda v: float(v.replace(",", "."))
    out = []
    for r in rows[1:]:
        d = {h: (r[i].strip() if i < len(r) else "") for i, h in enumerate(head)}
        off = d.get("offset_m", "")
        out.append(dict(name=d["name"], type=d.get("type") or None, at=d["at"] or "start",
                        offset=("center" if off.lower() in ("", "center", "центр") else num(off)),
                        field=(num(d["field"]) if d.get("field") else None),
                        on=(d.get("on", "1") or "1").strip() not in ("0", "нет", "no", "false")))
    return out


def _write_device_placements(path: str, placements: Sequence[dict], header: Sequence[str] = ()) -> str:
    """Манифест устройств в CSV (обратное _read_device_placements): name;[type;]at;offset_m;[field;]on, «;», десятичная
    запятая. header — строки-комментарии в начало файла. Возврат пути."""
    num = lambda v: repr(float(v)).replace(".", ",")
    lines = [h if h.startswith("#") else "# " + h for h in header]
    rows = [_norm_row(p, _DEV_KEYS, "устройство") for p in placements]
    typed = any(p.get("type") for p in rows)
    fld = any(p.get("field") is not None for p in rows)  # колонка field — если хоть у одной записи свой множитель
    lines.append("name;" + ("type;" if typed else "") + "at;offset_m;" + ("field;" if fld else "") + "on")
    for p in rows:
        off = p.get("offset", "center")
        lines.append(";".join([str(p["name"])] + ([str(p["type"])] if typed else []) + [str(p.get("at") or "start"),
                               "center" if off in (None, "center") else num(off)]
                              + (["" if p.get("field") is None else num(p["field"])] if fld else [])
                              + ["1" if p.get("on", True) else "0"]))
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with io.open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    return path


_SCREEN_COLS = ("screen_id", "source", "mode", "dist_m", "los_h_mrad", "los_v_mrad", "tilt_h_mrad", "tilt_v_mrad",
                "roll_mrad", "width_mm", "height_mm", "gx", "gy", "gz", "extract_mrad", "offset_m")


def _read_screens(path: str) -> List[Screen]:
    """Манифест экранов (CSV «;», десятичная запятая или точка, «#» — комментарий; формат undulators/screens.csv):
    screen_id;source;mode;dist_m;los_h_mrad;los_v_mrad;tilt_h_mrad;tilt_v_mrad;roll_mrad;width_mm;height_mm;gx;gy;gz;
    extract_mrad[;offset_m]. Обязательны screen_id, source, mode; пустые поля — по умолчанию (см. Screen)."""
    import csv
    with io.open(path, encoding="utf-8-sig") as fh:
        rows = [r for r in csv.reader(fh, delimiter=";") if r and r[0].strip() and not r[0].lstrip().startswith("#")]
    if not rows:
        return []
    head = [h.strip().lower() for h in rows[0]]
    miss = [h for h in ("screen_id", "source", "mode") if h not in head]
    if miss:
        raise ValueError(f"{path}: нет колонок {', '.join(miss)} (формат: {';'.join(_SCREEN_COLS)})")
    unknown = [h for h in head if h not in _SCREEN_COLS]
    if unknown:
        raise ValueError(f"{path}: неизвестные колонки {', '.join(unknown)}")
    out = []
    for r in rows[1:]:
        d = {h: (r[i].strip() if i < len(r) else "") for i, h in enumerate(head)}
        kw = {}
        for h in _SCREEN_COLS[3:]:
            if d.get(h):
                kw[h] = float(d[h].replace(",", "."))
        out.append(Screen(d["screen_id"], d["source"], mode=d["mode"].lower(), **kw))
    return out


def _write_screens(path: str, screens: Sequence[Screen], header: Sequence[str] = ()) -> str:
    """Манифест экранов в CSV (обратное read_screens; формат undulators/screens.csv, десятичная запятая).
    header — строки-комментарии в начало файла. Возврат пути."""
    num = lambda v: repr(float(v)).replace(".", ",")
    lines = [h if h.startswith("#") else "# " + h for h in header]
    lines.append(";".join(_SCREEN_COLS))
    for s in screens:
        vals = [s.name, s.source, s.mode,
                "" if s.mode == "global" else num(s.dist_m),
                num(s.los_h_mrad), num(s.los_v_mrad), num(s.tilt_h_mrad), num(s.tilt_v_mrad), num(s.roll_mrad),
                num(s.width_mm), num(s.height_mm),
                *("" if v is None else num(v) for v in (s.gx, s.gy, s.gz)),
                "" if s.extract_mrad is None else num(s.extract_mrad),
                "" if s.offset_m is None else num(s.offset_m)]
        lines.append(";".join(vals))
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with io.open(path, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    return path


def set_undulator_gaps(ring, gaps, names: Optional[Sequence[str]] = None) -> Dict[str, float]:
    """Зазоры ондуляторов кольца, мм (ручки undulator.und_NN.gap ядра; und_NN — порядок вдоль кольца).
    gaps — число (всем), список (по порядку вдоль кольца) или словарь {ондулятор: зазор} (ключ — und_NN или имя из
    names: имена ондуляторов по порядку, их даёт Lattice.with_undulators — lat.set_undulator_gaps(ring, …)
    подставляет сам; не названные не трогаются). Возврат {und_NN: зазор}. Ставятся транзитом ядра (как все
    ручки): RESET/apply_perturb их сбросят."""
    from .response import Index
    from .knobs import knob
    idx = Index(ring)
    ids = [g for g, _ in idx.undulators()]
    if not ids:
        raise ValueError("в кольце нет ондуляторов")
    alias = {g: g for g in ids}
    if names is not None:
        if len(names) != len(ids):
            raise ValueError(f"имён ондуляторов {len(names)}, в кольце {len(ids)}")
        alias.update({str(n): g for n, g in zip(names, ids)})
    if isinstance(gaps, dict):
        bad = [str(k) for k in gaps if str(k) not in alias]
        if bad:
            raise ValueError(f"нет ондуляторов {', '.join(bad)}; есть: {', '.join(names or ids)}")
        want = {alias[str(k)]: float(v) for k, v in gaps.items()}
    elif isinstance(gaps, (int, float)):
        want = {g: float(gaps) for g in ids}
    else:
        gl = [float(v) for v in gaps]
        if len(gl) != len(ids):
            raise ValueError(f"зазоров {len(gl)}, ондуляторов {len(ids)}")
        want = dict(zip(ids, gl))
    for g, v in want.items():
        knob(ring, f"undulator.{g}.gap", idx=idx).set(v)
    return want


@dataclasses.dataclass
class Screen:
    """Фотонный экран (не элемент трека — таблица screens). Режимы:
      orbit  — ОБЩИЙ: source — любой объект решётки: элемент (адрес SP05.D1, SP05.B.1; «ИМЯ[k]» — k-й по ходу пучка;
               имя или тип, если он один; instance_id магнита) — дрейф, диполь, линза…; вставка DeviceType (имя
               экземпляра); ондулятор (имя или und_NN). Точка привязки — на опорной орбите на offset_m (м) ПО ОРБИТЕ
               от входного края объекта (None — середина; у диполя — точка дуги, у вставки и ондулятора — на их оси),
               свет — по касательной там; центр экрана — dist_m вдоль неё (± увод los_h/los_v). Источники света
               ищутся сами (ондуляторы, вставки, диполи — все, кто достаёт экран): объект — только место;
      axis   — прежняя запись orbit у ондулятора без offset_m: центр — dist_m вдоль его оси от середины;
      bend   — прежняя запись orbit у изгиба: source — «ИМЯ» (первое вхождение), «ИМЯ[k]» или instance_id; точка
               дуги под углом отбора extract_mrad от входа (None — середина);
      global — source: ондулятор; центр — явно (gx, gy, gz), м, в рамке решётки (геодезия), dist_m не нужен.
    Экран смотрит на точку привязки (± наклон tilt_h/tilt_v, крен roll). Как undulators/build_screens.py."""
    name: str
    source: str
    dist_m: float = 0.0
    width_mm: float = 50.0
    height_mm: float = 50.0
    mode: str = "axis"
    extract_mrad: Optional[float] = None
    los_h_mrad: float = 0.0
    los_v_mrad: float = 0.0
    tilt_h_mrad: float = 0.0
    tilt_v_mrad: float = 0.0
    roll_mrad: float = 0.0
    gx: Optional[float] = None
    gy: Optional[float] = None
    gz: Optional[float] = None
    offset_m: Optional[float] = None

    def __post_init__(self):
        if self.mode not in ("orbit", "axis", "bend", "global"):
            raise ValueError(f"экран {self.name}: mode orbit | axis | bend | global")
        if self.offset_m is not None:
            if self.mode not in ("orbit", "axis"):
                raise ValueError(f"экран {self.name}: offset_m (сдвиг от входа источника вдоль его оси) — "
                                 f"у mode='orbit' или 'axis'")
            if not float(self.offset_m) >= 0.0:
                raise ValueError(f"экран {self.name}: offset_m ≥ 0 — от входного края объекта по ходу пучка")
        if self.mode == "orbit" and self.extract_mrad is not None:
            raise ValueError(f"экран {self.name}: у mode='orbit' место на дуге — offset_m (м по орбите от входа), "
                             f"extract_mrad — у прежнего mode='bend'")
        if self.mode == "global":
            if None in (self.gx, self.gy, self.gz):
                raise ValueError(f"экран {self.name}: mode=global — нужны gx, gy, gz (м)")
        elif not self.dist_m > 0:
            raise ValueError(f"экран {self.name}: dist_m > 0")


@dataclasses.dataclass
class ScreenPose:
    """Положение экрана в пространстве (Lattice.screen_positions): center — центр, м; normal — нормаль (на источник);
    u, v — оси плоскости экрана (ширина, высота); dist_m — до источника, м; source — источник, как задан (U05,
    SP05.SBM); source_ref — он же в машине (und_NN или instance_id изгиба)."""
    name: str
    source: str
    source_ref: str
    source_kind: str
    mode: str
    center: object
    normal: object
    u: object
    v: object
    dist_m: float
    width_mm: float
    height_mm: float
    extract_mrad: float = 0.0
    offset_m: float = 0.0


def _rotv(vec, axis, ang):
    import numpy as np
    v = np.asarray(vec, float); a = np.asarray(axis, float)
    c, s_ = math.cos(ang), math.sin(ang)
    return v * c + np.cross(a, v) * s_ + a * float(np.dot(a, v)) * (1.0 - c)


def _screen_frame(n, roll=0.0):
    import numpy as np
    n = n / np.linalg.norm(n)
    up = np.array([0.0, 0.0, 1.0])
    if abs(float(np.dot(n, up))) > 0.999:
        up = np.array([1.0, 0.0, 0.0])
    u = np.cross(up, n); u /= np.linalg.norm(u)
    v = np.cross(n, u); v /= np.linalg.norm(v)
    if roll:
        u, v = _rotv(u, n, roll), _rotv(v, n, roll)
    return u, v


@dataclasses.dataclass
class Pose:
    """Поза элемента на опорной орбите (`Lattice.survey`): центр ящика, опорная рамка там (без крена элемента) и
    углы установки ящика в соглашении ядра (с креном TILT). planar — плоская решётка (прежняя формула step)."""
    element: "Element"
    s: float
    center: "object"                 # (3,) м
    axis: "object"                   # опорная рамка в центре: вдоль пучка, поперёк, верх
    uhat: "object"
    vhat: "object"
    yaw: float
    pitch: float
    roll: float
    planar: bool = True

    @property
    def L(self) -> float:
        return float(self.element.L)

    @property
    def angle(self) -> float:
        return float(self.element.angle)

    def box_frame(self):
        """Рамка ящика элемента (ось, uhat, vhat) — опорная, повёрнутая креном TILT вокруг оси."""
        psi = TILT_SIGN * float(self.element.tilt)
        return self.axis, _rotv(self.uhat, self.axis, psi), _rotv(self.vhat, self.axis, psi)


def pose_angles(axis, uhat, vhat=None):
    """Рамка (ось, uhat[, vhat]) → (yaw, pitch, roll) соглашения ядра `matrix_tracker.frame`: yaw вокруг вертикали,
    pitch вокруг повёрнутой поперечной (положительный — ось вниз), roll вокруг оси."""
    import numpy as np
    a = np.asarray(axis, float); u = np.asarray(uhat, float)
    yaw = math.atan2(a[1], a[0])
    pitch = math.atan2(-a[2], math.hypot(a[0], a[1]))
    u1 = np.array([-math.sin(yaw), math.cos(yaw), 0.0])
    roll = math.atan2(float(np.cross(u1, u) @ a), float(u1 @ u))
    return yaw, pitch, roll


def _frame_err(yaw, pitch, roll, a, u, v):
    """|frame(yaw, pitch, roll) − (a, u, v)| — самопроверка разложения позы."""
    import numpy as np
    import matrix_tracker as mt
    A, U, V = mt.frame(yaw, pitch, roll)
    return float(max(np.abs(A - a).max(), np.abs(U - u).max(), np.abs(V - v).max()))


def _orthonormal(a, u):
    import numpy as np
    a = a / np.linalg.norm(a)
    u = u - (u @ a) * a
    u = u / np.linalg.norm(u)
    return a, u, np.cross(a, u)


# ---------------------------------------------------------------------------------------------- геометрия
def step(x, y, theta, L, angle):
    """Один элемент вдоль опорной орбиты: (центр x, y, yaw центра, x, y, θ после) — формула
    lte_to_lattice.step (положительный ANGLE — поворот вправо, yaw убывает; +x наружу кольца)."""
    angle = -angle
    if abs(angle) > 1e-12 and L > 0:
        R = L / angle
        s_half = R * math.sin(angle / 2.0)
        t_half = R * (1.0 - math.cos(angle / 2.0))
        s_full = R * math.sin(angle)
        t_full = R * (1.0 - math.cos(angle))
        ct, st = math.cos(theta), math.sin(theta)
        return (x + s_half * ct - t_half * st, y + s_half * st + t_half * ct, theta + angle / 2.0,
                x + s_full * ct - t_full * st, y + s_full * st + t_full * ct, theta + angle)
    return (x + (L / 2.0) * math.cos(theta), y + (L / 2.0) * math.sin(theta), theta,
            x + L * math.cos(theta), y + L * math.sin(theta), theta)


# ---------------------------------------------------------------------------------------------- решётка
class Lattice:
    """Последовательность элементов (дрейфы включительно) + паспорт: энергия (МэВ), ВЧ (МВ, кратность), число
    суперпериодов. report — что не перенесено при импорте .lte (тип/параметр → число элементов)."""

    def __init__(self, name: str = "lattice", elements: Iterable[Element] = (), energy_mev: float = 6000.0,
                 rf: Optional[Tuple[float, int]] = None, superperiods: int = 1, report: Optional[dict] = None,
                 line: Optional[bool] = None, aperture: Optional[tuple] = None, particle=None):
        self.name = str(name)
        # частица пучка (synchrotronsim.particles: имя, Particle, словарь; None — электрон) → паспорт машины
        # (MachineMeta.particle) → ядро. Силы элементов k = qB/p — уже для своей частицы (как MAD-X/elegant)
        self.particle = particle                       # свойство: хранится каноническая запись (электрон — None)
        self.screens: List[Screen] = []
        self.girders: List[Tuple[str, List[int]]] = []  # опоры: (имя, индексы элементов в self.elements)
        self.aperture_rules: Dict[str, tuple] = {}     # match (* | kind:<вид> | <тип>) → (форма, ax, ay, dx, dy), м
        if aperture is not None:
            self.set_aperture("*", *aperture)
        self.line = line                     # None — по геометрии; True — открытая линия (порталы); False — кольцо
        self.elements: List[Element] = []
        # вхождения ячеек (lt.Cell): [шаблон, явное имя | None, индекс первого, индекс последнего элемента]
        self._cells: List[list] = []
        # типы ондуляторов (with_undulators, from_machine): {имя типа: UndulatorType}, {группа ондулятора: тип}
        self.undulator_types: Dict[str, "UndulatorType"] = {}
        self._und_type_of: Dict[str, str] = {}
        # резонаторы-устройства (with_devices, from_machine): {имя типа: CavityType}, опись [{name, type, …}]
        self.cavity_types: Dict[str, "CavityType"] = {}
        self.cavities: List[dict] = []
        # устройства DeviceType (with_devices): {имя типа: DeviceType}, опись [{name, type, at, offset, s}]
        self.device_types: Dict[str, "DeviceType"] = {}
        self.devices: List[dict] = []
        self.energy_mev = float(energy_mev)
        self.rf = rf
        self.superperiods = int(superperiods)
        self.report = dict(report or {})
        self.extend(elements)

    def add(self, *elements) -> "Lattice":
        """Элементы и ячейки (lt.Cell — именованный супериод) в конец решётки."""
        for e in elements:
            if isinstance(e, Cell):
                if e.elements:
                    a = len(self.elements)
                    self.elements.extend(e.elements)
                    self._cells.append([e.name, e.fixed, a, len(self.elements) - 1])
                continue
            if not isinstance(e, Element):
                raise TypeError(f"элемент решётки — Element или Cell, не {type(e).__name__}")
            self.elements.append(e)
        return self

    # ---- ячейки и адреса элементов
    def cells(self) -> List[dict]:
        """Супериоды решётки (вхождения lt.Cell) по порядку: {name, template, i_first, i_last, members}. Имена:
        шаблон, встреченный несколько раз, — имя+номер (SP01…), один раз — имя; явные — cell.named(…). members —
        индексы элементов по ходу пучка; у ячейки, разрезанной плоскостью старта (Facility(start=…)), i_first > i_last:
        её начало — в конце списка, хвост — в начале (members — i_first…конец, затем 0…i_last)."""
        from collections import Counter
        cnt = Counter(t for t, fx, a, b in self._cells if fx is None)
        seen = Counter()
        out = []
        n = len(self.elements)
        for t, fx, a, b in self._cells:
            if fx is not None:
                nm = fx
            elif cnt[t] == 1:
                nm = t
            else:
                seen[t] += 1
                nm = f"{t}{seen[t]:0{max(2, len(str(cnt[t])))}d}"
            members = list(range(a, b + 1)) if a <= b else list(range(a, n)) + list(range(0, b + 1))
            out.append(dict(name=nm, template=t, i_first=a, i_last=b, members=members))
        names = [c["name"] for c in out]
        dup = sorted({n for n in names if names.count(n) > 1})
        if dup:
            raise ValueError(f"ячейки с одинаковыми именами: {', '.join(dup)} (явное имя named() совпало с "
                             f"автоматическим?)")
        return out

    def addresses(self) -> List[str]:
        """Адрес каждого элемента: «<ячейка>.<тип>» (повтор типа в ячейке — «.<k>»); вне ячеек — «<тип>», а при
        повторах в решётке — «<тип>[k]» (k-е вхождение вдоль кольца, с 1). Тип — e.dev (имя, если тип не задан).
        У решётки со сдвинутым стартом (Facility(start=…)) адреса — прежние, чистой решётки (хранятся явно)."""
        from collections import Counter, defaultdict
        fixed = getattr(self, "_addr_fixed", None)
        if fixed is not None and len(fixed) == len(self.elements):
            return list(fixed)
        n = len(self.elements)
        cell_of = [None] * n
        for c in self.cells():
            for k in c["members"]:
                cell_of[k] = c["name"]
        # кусок дрейфа после вставки устройства (parent) считается вхождением ИСХОДНОГО дрейфа (один раз на дрейф):
        # номера соседей того же типа не съезжают; адрес самого куска — по его имени (<устройство>_DA|_DB)
        firsts = set()
        seen_par = set()
        for k, e in enumerate(self.elements):
            par = getattr(e, "parent", None)
            if par is None or par not in seen_par:
                firsts.add(k)
                if par is not None:
                    seen_par.add(par)
        cnt = lambda e: getattr(e, "_parent_dev", None) or e.dev
        inst = lambda e: getattr(e, "_device", None)       # элемент устройства DeviceType — адрес по экземпляру,
        firsts = {k for k in firsts if inst(self.elements[k]) is None}   # в счёт ячеек и решётки не входит
        per_dev = Counter((inst(e), e.name) for e in self.elements if inst(e) is not None)
        seen_dev = defaultdict(int)
        per_cell = Counter((cell_of[k], cnt(self.elements[k])) for k in firsts if cell_of[k] is not None)
        total = Counter(cnt(self.elements[k]) for k in firsts)
        seen_cell, seen_all = defaultdict(int), defaultdict(int)
        out = []
        for k, e in enumerate(self.elements):
            d = cnt(e)
            c = cell_of[k]
            if k in firsts:
                seen_all[d] += 1
                if c is not None:
                    seen_cell[(c, d)] += 1
            if inst(e) is not None:
                key = (inst(e), e.name)
                seen_dev[key] += 1
                out.append(f"{key[0]}.{e.name}" if per_dev[key] == 1 else f"{key[0]}.{e.name}.{seen_dev[key]}")
            elif getattr(e, "parent", None) is not None:
                out.append(f"{c}.{e.dev}" if c is not None else e.dev)
            elif c is not None:
                out.append(f"{c}.{d}" if per_cell[(c, d)] == 1 else f"{c}.{d}.{seen_cell[(c, d)]}")
            else:
                out.append(d if total[d] == 1 else f"{d}[{seen_all[d]}]")
        return out

    def address(self, k: int) -> str:
        """Адрес элемента номер k (индекс в self.elements)."""
        return self.addresses()[int(k)]

    def _clean_order(self) -> List[int]:
        """Индексы элементов в порядке ЧИСТОЙ решётки (от её s = 0): у решётки со сдвинутым стартом
        (Facility(start=…)) — по кругу от элемента, бывшего первым; иначе — по порядку."""
        k0 = int(getattr(self, "_clean_first", 0) or 0)
        n = len(self.elements)
        return list(range(k0, n)) + list(range(0, k0))

    def find(self, addr: str) -> List[int]:
        """Индексы элементов по адресу: «SP05.QF1A», «SP05.BPM.3» — точный адрес; «SP05» — вся ячейка; «QF1A» —
        все элементы типа; «QF1A[12]» — 12-й элемент типа вдоль кольца; шаблоны fnmatch по адресам и типам
        («SP*.QF1A», «QF*»). Нет ни одного — ValueError."""
        import fnmatch
        s = str(addr).strip()
        A = self.addresses()
        if s in A:
            return [A.index(s)]
        cells = {c["name"]: c for c in self.cells()}
        if s in cells:
            return list(cells[s]["members"])
        dev = [k for k, e in enumerate(self.elements) if getattr(e, "_device", None) == s]
        if dev:                                            # экземпляр устройства DeviceType — все его элементы
            return dev
        m = re.fullmatch(r"(.+?)\[(\d+)\]", s)
        if m:                                              # k-е вдоль ЧИСТОЙ решётки (от её s = 0)
            ks = [k for k in self._clean_order()
                  if self.elements[k].dev == m.group(1) or self.elements[k].name == m.group(1)]
            j = int(m.group(2))
            if not 1 <= j <= len(ks):
                raise ValueError(f"адрес {s!r}: {m.group(1)} встречается {len(ks)} раз")
            return [ks[j - 1]]
        ks = [k for k, e in enumerate(self.elements) if e.dev == s or e.name == s]
        if not ks and any(ch in s for ch in "*?"):
            ks = [k for k, a in enumerate(A) if fnmatch.fnmatchcase(a, s)
                  or fnmatch.fnmatchcase(self.elements[k].dev, s)]
        if not ks:
            raise ValueError(f"адрес {s!r}: элементов нет (SP05.QF1A, SP05.BPM.3, SP05, QF1A, QF1A[12], SP*.QF1A)")
        return ks

    def with_cells(self, layout: "CellLayout") -> "Lattice":
        """Новая решётка с супериодами по инструкции lt.CellLayout ({имя: [первый, последний]}); эта решётка не
        меняется (как with_devices); прежние супериоды заменяются. lattice_clean = lattice_flat.with_cells(cell_layout).
        Номер за пределами решётки — ValueError."""
        if not isinstance(layout, CellLayout):
            raise TypeError(f"Lattice.with_cells: инструкция lt.CellLayout, а не {type(layout).__name__}")
        out = self._copy()
        layout._apply_to(out)
        return out

    def _copy(self) -> "Lattice":
        """Копия решётки: свои списки и словари (элементы — те же объекты, как у ячеек и списков)."""
        out = _copy.copy(self)
        for k, v in vars(self).items():
            if isinstance(v, (list, dict, set)):
                setattr(out, k, _copy.copy(v))
        out._cells = [list(c) for c in self._cells]
        return out

    @property
    def particle(self):
        """Частица пучка — объект synchrotronsim.particles.Particle (не задана — электрон)."""
        from .particles import get as _get
        return _get(self._particle)

    @particle.setter
    def particle(self, p):
        from .model import particle_canon
        self._particle = particle_canon(p)

    def extend(self, elements) -> "Lattice":
        """Последовательность элементов и ячеек; одна ячейка (lt.Cell) — как одно вхождение."""
        if isinstance(elements, Cell):
            return self.add(elements)
        return self.add(*list(elements))

    def undulator(self, period, n_periods, B0=None, K=None, name="", **kw) -> "Lattice":
        """Добавить ондулятор (Undulator) при энергии решётки."""
        return self.extend(Undulator(period, n_periods, B0=B0, K=K, energy_mev=self.energy_mev, name=name, **kw))

    def screen(self, name, source, dist_m=0.0, **kw) -> "Lattice":
        """Фотонный экран (Screen) — в таблицу screens машины (dist_m не нужен при mode="global").

        Устаревшее (работает как прежде): экраны установки — ScreenSet([Screen(…), …]) или ScreenSet.load(csv) в
        Facility(…, screens=…)."""
        self.screens.append(Screen(name, str(source), float(dist_m), **kw))
        return self

    def add_screens(self, screens) -> "Lattice":
        """Экраны — список Screen (или ScreenSet); манифест читается отдельно: ScreenSet.load(путь). Имена не должны
        повторяться."""
        if isinstance(screens, (str, os.PathLike)):
            raise TypeError("add_screens: экраны — список Screen, а не путь (манифест читается отдельно: "
                            "ScreenSet.load(путь))")
        screens = list(screens)
        names = [s.name for s in self.screens] + [s.name for s in screens]
        dup = sorted({n for n in names if names.count(n) > 1})
        if dup:
            raise ValueError(f"экраны с одинаковыми именами: {', '.join(dup)}")
        self.screens.extend(screens)
        return self

    def screen_positions(self) -> List["ScreenPose"]:
        """Где стоят экраны решётки (по номинальной геометрии): [ScreenPose] в порядке self.screens — центр, нормаль
        (смотрит на источник), оси плоскости u/v, расстояние до источника, источник (как задан и в машине)."""
        import numpy as np
        if not self.screens:
            return []
        t = self.tables()["screens"]
        out = []
        given = {s.name: s.source for s in self.screens}
        for r in t["rows"]:
            d = dict(zip(t["header"], r))
            v3 = lambda p: np.array([float(d[p + "x"]), float(d[p + "y"]), float(d[p + "z"])])
            out.append(ScreenPose(name=d["screen_id"], source=given.get(d["screen_id"], d["source_ref"]),
                                  source_ref=d["source_ref"], source_kind=d["source_kind"],
                                  mode=d["mode"], center=v3("c"), normal=v3("n"), u=v3("u"), v=v3("v"),
                                  dist_m=float(d["dist_m"]), width_mm=float(d["width_mm"]),
                                  height_mm=float(d["height_mm"]), extract_mrad=float(d["extract_mrad"]),
                                  offset_m=float(d.get("offset_m") or 0.0)))
        return out

    def add_girder(self, members, name: Optional[str] = None) -> "Lattice":
        """Опора (гирдер): элементы members — индексы в self.elements (range, список) или сами элементы (по
        тождеству). Опора — жёсткая группа element_groups вида girder (документ, БД, селектор group:<имя>); её
        концы смещаются розыгрышем MachineVariant.random(…, {"girder": {"dx": σ, "dy": σ}}) — как errors.py."""
        ks = []
        for m in members:
            if isinstance(m, Element):
                hit = [k for k, e in enumerate(self.elements) if e is m]
                if len(hit) != 1:
                    raise ValueError(f"опора: элемент {m.name} встречается {len(hit)} раз — задайте индексы")
                ks.append(hit[0])
            else:
                k = int(m)
                if not 0 <= k < len(self.elements):
                    raise ValueError(f"опора: индекс {k} вне решётки")
                ks.append(k)
        if not ks:
            raise ValueError("опора без элементов")
        self.girders.append((name or f"G{len(self.girders) + 1:03d}", sorted(set(ks))))
        return self

    def girders_by_gap(self, min_gap: float = 0.3) -> "Lattice":
        """Опоры без чертежей — по промежуткам (как errors.girders_by_gap): подряд идущие элементы-строки без
        промежутка > min_gap (дрейфы и резонаторы между ними) стоят на одной опоре; полюса ондуляторов (group) рвут
        опору и на опоры не попадают. Заменяет прежние опоры. Это ПРЕДПОЛОЖЕНИЕ о компоновке."""
        self.girders = []
        cur, gap = [], 0.0
        for k, e in enumerate(self.elements):
            if e.kind in ("drift", "cavity"):
                gap += e.L
                continue
            if e.kind == "srot":
                continue
            if e.group:
                if cur:
                    self.add_girder(cur)
                cur, gap = [], 0.0
                continue
            if cur and gap > min_gap:
                self.add_girder(cur)
                cur = []
            cur.append(k)
            gap = 0.0
        if cur:
            self.add_girder(cur)
        return self

    def set_aperture(self, match: str, shape: str, ax: float, ay: float, dx: float = 0.0, dy: float = 0.0) -> "Lattice":
        """Правило камеры: match — * (все), kind:<вид>, <тип устройства>; форма ellipse | rect | none; полуоси и
        смещение центра — м. Камера отдельного элемента — Element(aperture=(форма, ax, ay[, dx, dy]))."""
        from .apertures import SHAPES, valid
        if shape not in SHAPES or not shape:
            raise ValueError("камера: форма ellipse | rect | blade+x | blade-x | blade+y | blade-y | none")
        if not valid(SHAPES[shape], ax, ay):
            raise ValueError("камера: полуоси > 0 (лезвие — конечный край)")
        self.aperture_rules[str(match)] = (shape, float(ax), float(ay), float(dx), float(dy))
        return self

    def __len__(self):
        return len(self.elements)

    def __repr__(self):
        c = collections.Counter(e.kind for e in self.elements)
        return (f"Lattice({self.name!r}, {len(self.elements)} элементов: "
                + ", ".join(f"{k} {n}" for k, n in sorted(c.items())) + f", C = {self.length:.6f} м)")

    @property
    def length(self) -> float:
        return float(sum(e.L for e in self.elements))

    # ---- геометрия --------------------------------------------------------------------------------------
    @property
    def planar(self) -> bool:
        """Плоская решётка: ни один изгиб не повёрнут (TILT = 0) и нет плоскостей поворота — формула step."""
        return not any((e.angle and e.tilt) or (e.kind == "srot" and e.tilt) for e in self.elements)

    def device_frames(self) -> Dict[str, dict]:
        """Рамки экземпляров устройств DeviceType по опорной орбите (один обход): {экземпляр: {type, ks (индексы
        элементов), P_in, P_out (точки входа и выхода, м), C (центр — середина), A (ось — направление входа; выход
        коллинеарен), U, V (поперечные входа: U — горизонтальная, V — верх), L (длина по пути)}}. Вставка — жёсткое
        тело: неточность и положение «вставки целиком» — сдвиг и поворот вокруг C в рамке (A, U, V)."""
        import numpy as np
        ks: Dict[str, List[int]] = {}
        for k, e in enumerate(self.elements):
            nm = getattr(e, "_device", None)
            if nm is not None:
                ks.setdefault(str(nm), []).append(k)
        if not ks:
            return {}
        for nm, v in ks.items():
            if v[-1] - v[0] + 1 != len(v):
                raise ValueError(f"устройство {nm}: элементы не подряд (плоскость старта внутри устройства?)")
        rec = self._walk(marks={k for v in ks.values() for k in (v[0], v[-1] + 1)})
        out = {}
        for nm, v in ks.items():
            P0, (a, u, w) = rec[v[0]]
            P1 = rec[v[-1] + 1][0]
            out[nm] = dict(type=str(getattr(self.elements[v[0]], "_device_type", "") or ""), ks=list(v),
                           P_in=np.asarray(P0, float), P_out=np.asarray(P1, float), C=0.5 * (P0 + P1),
                           A=np.asarray(a, float), U=np.asarray(u, float), V=np.asarray(w, float),
                           L=float(sum(float(self.elements[k].L) for k in v)))
        return out

    def survey(self) -> List[Pose]:
        """Позы элементов по опорной орбите от (0, 0, 0) вдоль X (см. шапку модуля). У решётки со сдвинутым стартом
        (Facility(start=…)) обход начинается в позе плоскости старта по чистой решётке — координаты зала те же."""
        return self._walk()[0]

    def _walk(self, upto: Optional[int] = None, marks=None):
        """(позы, точка конца, рамка конца (ось, поперечная, верх)). upto — индекс элемента: вернуть
        (точка, рамка, θ) у его ВХОДА (θ — накопленный угол плоской решётки, у неплоской — None). marks — набор
        индексов: вернуть {k: (точка, рамка)} у входа каждого (k = число элементов — конец решётки) за один обход.
        Начало обхода — начало координат или поза плоскости старта (_origin решётки со сдвинутым стартом)."""
        import numpy as np
        out: List[Pose] = []
        org = getattr(self, "_origin", None)
        rec = {} if marks is not None else None
        if self.planar:
            x = y = th = s = 0.0
            if org is not None:
                x, y, th = float(org["P"][0]), float(org["P"][1]), float(org["th"])
            up = np.array([0.0, 0.0, 1.0])
            for k_el, e in enumerate(self.elements):
                if k_el == upto:
                    a = np.array([math.cos(th), math.sin(th), 0.0])
                    return np.array([x, y, 0.0]), (a, np.cross(up, a), up), th
                if rec is not None and k_el in marks:
                    a = np.array([math.cos(th), math.sin(th), 0.0])
                    rec[k_el] = (np.array([x, y, 0.0]), (a, np.cross(up, a), up.copy()))
                xc, yc, yaw, x, y, th = step(x, y, th, e.L, e.angle)
                a = np.array([math.cos(yaw), math.sin(yaw), 0.0])
                out.append(Pose(e, s, np.array([xc, yc, 0.0]), a, np.cross(up, a), up, yaw, 0.0,
                                TILT_SIGN * e.tilt, True))
                s += e.L
            a = np.array([math.cos(th), math.sin(th), 0.0])
            if upto is not None:
                return np.array([x, y, 0.0]), (a, np.cross(up, a), up), th
            if rec is not None:
                if len(self.elements) in marks:
                    rec[len(self.elements)] = (np.array([x, y, 0.0]), (a, np.cross(up, a), up.copy()))
                return rec
            return out, np.array([x, y, 0.0]), (a, np.cross(up, a), up)
        P = np.zeros(3)
        a, u, v = np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]), np.array([0.0, 0.0, 1.0])
        if org is not None:
            P = np.array(org["P"], float)
            a, u, v = (np.array(org[k], float) for k in ("a", "u", "v"))
        s = 0.0
        for k_el, e in enumerate(self.elements):
            if k_el == upto:
                return P.copy(), (a.copy(), u.copy(), v.copy()), None
            if rec is not None and k_el in marks:
                rec[k_el] = (P.copy(), (a.copy(), u.copy(), v.copy()))
            psi = TILT_SIGN * float(e.tilt)
            L, th = float(e.L), float(e.angle)
            if e.kind == "srot":                                # плоскость поворота: рамка вокруг оси пучка
                a, u, v = _orthonormal(a, _rotv(u, a, psi))
                yaw, pitch, roll = pose_angles(a, u)
                out.append(Pose(e, s, P.copy(), a, u, v, yaw, pitch, roll, False))
                continue
            if th and L > 0:                                    # изгиб в своей (повёрнутой на TILT) плоскости
                ue, ve = _rotv(u, a, psi), _rotv(v, a, psi)
                rho = L / th
                Pm = P + rho * (math.sin(th / 2) * a - (1.0 - math.cos(th / 2)) * ue)
                am, um, vm = (_rotv(w, ve, -th / 2) for w in (a, u, v))
                P = P + rho * (math.sin(th) * a - (1.0 - math.cos(th)) * ue)
                a, u, v = _orthonormal(_rotv(a, ve, -th), _rotv(u, ve, -th))
                am, um, vm = _orthonormal(am, um)
            else:
                Pm = P + 0.5 * L * a
                am, um, vm = a, u, v
                P = P + L * a
            ba, bu, bv = am, _rotv(um, am, psi), _rotv(vm, am, psi)
            yaw, pitch, roll = pose_angles(ba, bu)
            err = _frame_err(yaw, pitch, roll, ba, bu, bv)
            if err > 1e-9:
                raise RuntimeError(f"{e.name}: поза ящика не раскладывается в yaw/pitch/roll ({err:.3g})")
            out.append(Pose(e, s, Pm, am, um, vm, yaw, pitch, roll, False))
            s += L
        if upto is not None:
            return P.copy(), (a.copy(), u.copy(), v.copy()), None
        if rec is not None:
            if len(self.elements) in marks:
                rec[len(self.elements)] = (P.copy(), (a.copy(), u.copy(), v.copy()))
            return rec
        return out, P, (a, u, v)

    def closure(self) -> dict:
        """Замкнутость кольца: зазор конца и начала (м), Σ угла (рад, доля 2π), невязка угла (рад), closed —
        зазор < 1 мкм и невязка угла < 1 мкрад (кольцо), иначе линия (портал). У неплоской решётки невязка угла —
        угол поворота рамки конца относительно рамки начала (ось, поперечная, верх). Начало — начало обхода
        (у решётки со сдвинутым стартом — плоскость старта)."""
        tot = sum(e.angle for e in self.elements)
        turns = round(tot / (2 * math.pi))
        org = getattr(self, "_origin", None)
        if self.planar:
            x = y = th = 0.0
            if org is not None:
                x, y, th = float(org["P"][0]), float(org["P"][1]), float(org["th"])
            for e in self.elements:
                _, _, _, x, y, th = step(x, y, th, e.L, e.angle)
            dth = tot - 2 * math.pi * turns
            gap = math.hypot(x, y) if org is None else math.hypot(x - float(org["P"][0]), y - float(org["P"][1]))
        else:
            import numpy as np
            _, P, (a, u, v) = self._walk()
            R = np.column_stack([a, u, v])                    # конец в координатах начала (начало — единичная)
            if org is not None:
                R = np.column_stack([org["a"], org["u"], org["v"]]).T @ R
                P = P - np.asarray(org["P"], float)
            w = 0.5 * np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]])
            dth = math.atan2(float(np.linalg.norm(w)), 0.5 * (float(np.trace(R)) - 1.0))
            gap = float(np.linalg.norm(P))
        return dict(gap_m=gap, angle_sum=tot, turns=turns, angle_err=dth, length=self.length, planar=self.planar,
                    closed=bool(turns != 0 and gap < 1e-6 and abs(dth) < 1e-6))

    def nsl_dev(self) -> Dict[str, int]:
        """Срезы сектор/кик-тела по типам устройств (N_SLICES из .lte) — для CppRing(nsl_dev=…)."""
        out = {}
        for e in self.elements:
            if e.n_slices and e.kind in ("dipole", "quad", "sext", "oct", "multipole"):
                out.setdefault(e.dev, int(e.n_slices))
        return out

    # ---- таблицы БД ------------------------------------------------------------------------------------
    def tables(self, lattice_id: int = 900) -> Dict[str, dict]:
        """Таблицы БД этой решётки ({имя: {"header", "rows"}}) — вход MemoryRepository и write_tables."""
        import matrix_tracker as mt
        QP = float(mt.QP)
        lid = str(int(lattice_id))
        f = lambda v: repr(float(v))
        lc_head = ["lattice_id", "instance_id", "device_type_id", "x", "y", "z", "yaw", "pitch", "roll", "arg_val",
                   "correct_coeff", "mat_B", "mat_G", "mat_S", "mat_O", "mat_Gv", "eff_length", "kind", "n_slices",
                   "edge1", "edge2", "lf1", "lf2"]
        lc, cn, mp, cav, devs, prm_rows = [], [], [], [], {}, []
        with_tilt = (not self.planar) or any(e.tilt for e in self.elements if e.kind not in NOT_MAGNETS)
        if with_tilt:                                   # проектный крен — отдельным столбцом (строки — в опорной рамке)
            lc_head = lc_head + ["tilt"]
        iid = 0
        last = None                                     # (ключ склейки x, y, z, вид; элемент; параметры) прошлой строки
        iid_of: Dict[int, int] = {}                     # индекс элемента в self.elements → instance_id
        geo: Dict[int, Pose] = {}                       # индекс → поза
        for k_el, ps in enumerate(self.survey()):
            e = ps.element
            xc, yc, yaw = float(ps.center[0]), float(ps.center[1]), ps.yaw
            if e.kind in ("drift", "srot"):
                continue
            if e.kind == "cavity":
                opt = lambda v: "" if v is None else f(v)
                pos = ([f(xc), f(yc), "0.0", f(math.cos(yaw)), f(math.sin(yaw)), "0.0"] if ps.planar else
                       [*(f(c) for c in ps.center), *(f(c) for c in ps.axis)])
                cid = getattr(e, "_cav_id", None)          # id готовой машины (from_machine) — как есть, если свободен
                used = {r[0] for r in cav}
                if not cid or cid in used:
                    k_c = len(cav) + 1
                    while f"{e.name}_{k_c}" in used:
                        k_c += 1
                    cid = f"{e.name}_{k_c}"
                cav.append([cid, lid, *pos, "", getattr(e, "_cav_note", e.name),
                            f(e.volt_mv) if e.cav_own else "", opt(e.phase_deg) if e.cav_own else "",
                            opt(e.harmonic) if e.cav_own else ""])
                cav[-1].append((e.volt_mv, e.cav_own))  # временно: доля считается ниже (среди общих)
                continue
            iid += 1
            iid_of[k_el] = iid
            geo[k_el] = ps
            L = float(e.L)
            matB = matG = matS = matO = 0.0
            matGv = ""
            normal: Dict[int, float] = {}
            skew: Dict[int, float] = {}
            if e.kind == "dipole":
                if L <= 0:
                    raise ValueError(f"{e.name}: изгиб нулевой длины")
                matB = -e.angle / (QP * L)
            if e.hkick:                                # кик прямого элемента: Δpx = θ (mat_B у толстого, K₀ у тонкого)
                if L > 0:
                    matB += e.hkick / (QP * L)
                else:
                    normal[0] = normal.get(0, 0.0) + e.hkick / QP
            if e.vkick:
                skew[0] = skew.get(0, 0.0) + (e.vkick / (QP * L) if L > 0 else e.vkick / QP)
            if L > 0:
                matG, matS, matO = e.k1 / QP, e.k2 / QP, e.k3 / QP
                if e.k1v is not None:
                    matGv = f(e.k1v / QP)
            else:                                      # тонкий элемент: силы — интегральные, в полином
                for n, v in ((1, e.k1), (2, e.k2), (3, e.k3)):
                    if v:
                        normal[n] = normal.get(n, 0.0) + v / QP
            for n, v in e.knl.items():                 # Kₙ = QP·normal (n ≥ 1); K₀ = −QP·normal₀
                if v:
                    normal[n] = normal.get(n, 0.0) + (-v / QP if n == 0 else v / QP)
            for n, v in e.ksl.items():
                if v:
                    skew[n] = skew.get(n, 0.0) + v / QP
            kind = "dq" if (e.kind == "dipole" and e.k1) else e.kind     # dq — изгиб с градиентом (как в БД)
            zc, pitch = ("0.0", "0.0") if ps.planar else (f(ps.center[2]), f(ps.pitch))
            lc.append([lid, str(iid), e.dev, f(xc), f(yc), zc, f(yaw), pitch, f(ps.roll), "-", "1.0",
                       f(matB), f(matG), f(matS), f(matO), matGv, f(L), kind, str(int(e.n_slices or 0)),
                       f(-e.e1), f(-e.e2), f(e.lf1), f(e.lf2)])
            if with_tilt:
                lc[-1].append(f(TILT_SIGN * e.tilt))
            prm = {}                                   # параметры элемента для ядра (element_params)
            if e.kind == "solenoid":
                prm["Bs"] = e.sol_ks / QP              # поле, Тл (как mat_*: при суррогатной энергии)
            if e.fringe:
                prm["fringe"] = float(e.fringe)
            prm.update(e.params)
            mkey = (lc[-1][3], lc[-1][4], lc[-1][5], kind)
            if last is not None and mkey == last[0]:       # склейка с предыдущим (как обмотки, Repository._elements)
                pe, pprm = last[1], last[2]
                why = ("матрица/вещество/линза/сепаратор/кик-карта не складываются" if kind in _NO_MERGE else
                       "разные камеры" if pe.aperture != e.aperture else
                       "разный крен TILT" if pe.tilt != e.tilt else
                       "кик-карта" if (pe.kickmap is not None or e.kickmap is not None) else
                       "разные параметры элемента" if pprm != prm else None)
                if why:
                    raise ValueError(f"{pe.name} и {e.name}: элементы нулевой длины одного вида в одной точке "
                                     f"склеиваются в один магнит (как обмотки), а {why} — разнесите их дрейфом")
            last = (mkey, e, dict(prm))
            for key, v in prm.items():
                prm_rows.append([lid, str(iid), key, f(v)])
            cn.append([lid, str(iid), e.dev, str(iid - 1) if iid > 1 else "", ""])
            for n in sorted(set(normal) | set(skew)):
                a, b = normal.get(n, 0.0), skew.get(n, 0.0)
                if a or b:
                    mp.append([lid, str(iid), str(n), f(a), f(b)])
            d = devs.setdefault(e.dev, dict(L=L, kind=kind, nsl=int(e.n_slices or 0)))
            if abs(d["L"] - L) > 1e-12:
                raise ValueError(f"тип {e.dev}: разные длины {d['L']} и {L} — задайте device у элементов")
        if not lc:
            raise ValueError("в решётке нет ни одного элемента кроме дрейфов")
        for k in range(len(cn) - 1):
            cn[k][4] = cn[k + 1][1]
        crabs = [e.crab_deg for e in self.elements if e.kind == "cavity"]
        shared = [r[-1][0] for r in cav if not r[-1][1]]
        vsum = sum(shared)
        for r in cav:
            v, own = r.pop()
            if own:
                r[8] = f(0.0)                          # своё напряжение — доля общего ВЧ не нужна
            else:
                r[8] = f(v / vsum) if vsum > 0 else f(1.0 / max(1, len(shared)))
        hw_head = ["device_type_id", "Active", "field_type", "eff_length", "edge_ff", "nominal_arg", "correct_coeff",
                   "field_direction"]
        hw = [[d, "True", "B", f(v["L"]), "0", "-", "1.0", "1"] for d, v in devs.items()]
        tr = [[d, v["kind"], "", str(v["nsl"]), "конструктор решётки"] for d, v in devs.items()]
        out = {"lattice_configs": {"header": lc_head, "rows": lc},
               "element_connectivity": {"header": ["lattice_id", "instance_id", "device_type_id", "prev_instance_id",
                                                   "next_instance_id"], "rows": cn},
               "hardware_library": {"header": hw_head, "rows": hw},
               "element_transforms": {"header": ["device_type_id", "kind", "active_coeffs", "n_slices", "notes"],
                                      "rows": tr}}
        if cav:
            out["rf_cavities"] = {"header": ["cavity_id", "lattice_id", "x", "y", "z", "nx", "ny", "nz", "volt_share",
                                             "note", "volt_mv", "phase_deg", "harmonic"], "rows": cav}
            if any(c is not None for c in crabs):          # краб-резонаторы — столбцом crab_deg (иначе таблица прежняя)
                out["rf_cavities"]["header"].append("crab_deg")
                for r, c in zip(cav, crabs):
                    r.append("" if c is None else f(c))
        if mp:
            out["multipoles"] = {"header": ["lattice_id", "instance_id", "order", "normal", "skew"], "rows": mp}
        if prm_rows:
            out["element_params"] = {"header": ["lattice_id", "instance_id", "key", "value"], "rows": prm_rows}
        groups = self._groups(iid_of, geo, lid)
        grows = [g["row"] for g in groups] + self._girder_rows(iid_of, geo, lid)
        if self._cells:                                    # супериоды (lt.Cell) — группы вида cell: адреса SP05.QF1A
            grows += self._girder_rows(iid_of, geo, lid, kind="cell", chains=[
                (c["name"], c["members"]) for c in self.cells()])
        dch: Dict[Tuple[str, str], List[int]] = {}         # устройства DeviceType — группы вида device:<тип>
        for k, e in enumerate(self.elements):
            if getattr(e, "_device", None) is not None:
                dch.setdefault((e._device, getattr(e, "_device_type", "") or ""), []).append(k)
        for (nm, tn), ks in dch.items():
            grows += self._girder_rows(iid_of, geo, lid, kind=f"device:{tn}", chains=[(nm, ks)])
        if grows:
            out["element_groups"] = {"header": ["group_id", "lattice_id", "kind", "pivot_x", "pivot_y", "pivot_z", "yaw",
                                                "pitch", "roll", "instance_ids"],
                                     "rows": grows}
        ap = []
        for match, (shape, ax, ay, dx, dy) in self.aperture_rules.items():
            ap.append([lid, match, shape, f(ax * 1e3), f(ay * 1e3), f(dx * 1e3), f(dy * 1e3), "конструктор"])
        for k_el, e in enumerate(self.elements):
            if e.aperture is not None and k_el in iid_of:
                a = tuple(e.aperture) + (0.0, 0.0)
                ap.append([lid, f"inst:{iid_of[k_el]}", str(a[0]), f(a[1] * 1e3), f(a[2] * 1e3), f(a[3] * 1e3),
                           f(a[4] * 1e3), e.name])
        if ap:
            out["apertures"] = {"header": ["lattice_id", "match", "shape", "ax_mm", "ay_mm", "dx_mm", "dy_mm", "note"],
                                "rows": ap}
        import numpy as np
        km_rows = []
        for k_el, e in enumerate(self.elements):
            if e.kickmap is not None and k_el in iid_of:
                km = e.kickmap
                arr = lambda v: "" if v is None else " ".join(repr(float(q)) for q in np.ravel(v))
                km_rows.append([lid, str(iid_of[k_el]), f(km.L), str(int(e.kick_nslice)), arr(km.x), arr(km.y),
                                arr(km.kx), arr(km.ky), arr(km.kx1), arr(km.ky1)])
        if km_rows:
            out["kick_maps"] = {"header": ["lattice_id", "instance_id", "length_m", "nslice", "x_m", "y_m", "kx_T2m2",
                                           "ky_T2m2", "kx1_Tm", "ky1_Tm"], "rows": km_rows}
        ut = {}                                            # типы ондуляторов: тип → группы und_NN
        for g in groups:
            tn = self._und_type_of.get(g["name"])
            if tn is not None:
                ut.setdefault(tn, []).append(g["gid"])
        if ut:
            rows_t = []
            for tn, gids in ut.items():
                sp = self.undulator_types[tn].spec(gids)
                j = lambda v: " ".join(repr(float(x)) for x in v)
                rows_t.append([lid, sp.type_id, f(sp.period), str(int(sp.n_periods)), f(sp.B0_ref), f(sp.gap_ref),
                               "" if sp.energy_mev is None else f(sp.energy_mev), j(sp.gap_mm), j(sp.gap_B0),
                               "|".join(sp.group_ids)])
            out["undulator_types"] = {"header": ["lattice_id", "type_id", "period_m", "n_periods", "B0_ref_T",
                                                 "gap_ref_mm", "energy_mev", "gap_mm", "gap_B0_T", "group_ids"],
                                      "rows": rows_t}
        if self.screens:
            dframes = self.device_frames() if self.screens else {}   # экраны на вставках тоже нужны (axis/orbit)
            out["screens"] = {"header": ["lattice_id", "screen_id", "source_ref", "source_kind", "cx", "cy", "cz", "nx",
                                         "ny", "nz", "ux", "uy", "uz", "vx", "vy", "vz", "width_mm", "height_mm", "mode",
                                         "dist_m", "extract_mrad", "los_h_mrad", "los_v_mrad", "tilt_h_mrad",
                                         "tilt_v_mrad", "roll_mrad", "offset_m"],
                              "rows": [self._screen_row(sc, groups, iid_of, geo, lid, dframes) for sc in self.screens]}
        from .machines import COLUMNS as M_COLS, _PROBES, particle_cell   # паспорт (энергия, ВЧ, порталы линии,
        ps = self.passport()                                # частица) — строка machines: без неё write_tables → open_db
        out["machines"] = {"header": list(M_COLS), "rows": [[   # давали машину без паспорта
            lid, ps["label"], f(ps["energy_mev"]), f(ps["rf"][0]), str(int(ps["rf"][1])), str(int(ps["superperiods"]))]
            + [f(ps[k]) if k in ps else "" for k in _PROBES] + [particle_cell(ps.get("particle"))]]}
        return out

    def _groups(self, iid_of, geo, lid):
        """Группы ондуляторов (подряд идущие элементы с одним group): und_NN по порядку, центр и yaw — середина
        от входа первого полюса до выхода последнего. [{gid, name, row, pivot, axis}]."""
        import numpy as np
        runs, cur, name = [], [], None
        for k, e in enumerate(self.elements):
            g = e.group if k in iid_of else None
            if g is None:                                  # дрейфы внутри ондулятора не рвут группу
                continue
            if g and g == name:
                cur.append(k)
            else:
                if cur and name:
                    runs.append((name, cur))
                cur, name = ([k], g) if g else ([], None)
        if cur and name:
            runs.append((name, cur))
        out = []
        for n_und, (gname, ks) in enumerate(runs, 1):
            gid = gname if gname.startswith("und_") else f"und_{n_und:02d}"
            ends = []
            for k, sgn in ((ks[0], -1), (ks[-1], +1)):
                ps = geo[k]
                xc, yc, yaw, L = float(ps.center[0]), float(ps.center[1]), ps.yaw, ps.L
                if ps.planar:
                    ends.append(np.array([xc + sgn * 0.5 * L * math.cos(yaw), yc + sgn * 0.5 * L * math.sin(yaw),
                                          0.0]))
                else:
                    ends.append(np.asarray(ps.center, float) + sgn * 0.5 * L * np.asarray(ps.axis, float))
            piv = 0.5 * (ends[0] + ends[1])
            d = ends[1] - ends[0]
            if geo[ks[0]].planar:
                yaw_g = math.atan2(d[1], d[0])
                row = [gid, lid, "undulator", repr(float(piv[0])), repr(float(piv[1])), repr(0.0), repr(yaw_g), "0",
                       "0", "|".join(str(iid_of[k]) for k in ks)]
                ax = np.array([math.cos(yaw_g), math.sin(yaw_g), 0.0])
                uh, vh = np.cross(np.array([0.0, 0.0, 1.0]), ax), np.array([0.0, 0.0, 1.0])
            else:
                ax, uh, vh = _orthonormal(d, np.asarray(geo[ks[0]].uhat, float))
                yaw_g, pitch_g, roll_g = pose_angles(ax, uh)
                row = [gid, lid, "undulator", *(repr(float(c)) for c in piv), repr(yaw_g), repr(pitch_g),
                       repr(roll_g), "|".join(str(iid_of[k]) for k in ks)]
            out.append(dict(gid=gid, name=gname, row=row, pivot=piv, axis=ax, uhat=uh, vhat=vh,
                            length=float(np.linalg.norm(d))))
        return out

    def _girder_rows(self, iid_of, geo, lid, chains=None, kind="girder"):
        """Строки element_groups опор (вид girder; chains/kind — те же строки для ячеек, вид cell): опорная точка —
        середина от входа первого до выхода последнего элемента, рамка — по хорде (как у групп ондуляторов); члены —
        строки решётки (все обмотки)."""
        import numpy as np
        rows = []
        for gname, ks in (self.girders if chains is None else chains):
            ks = [k for k in ks if k in iid_of]
            if not ks:
                continue
            ends = []
            for k, sgn in ((ks[0], -1), (ks[-1], +1)):
                ps = geo[k]
                if ps.planar:
                    ends.append(np.array([float(ps.center[0]) + sgn * 0.5 * ps.L * math.cos(ps.yaw),
                                          float(ps.center[1]) + sgn * 0.5 * ps.L * math.sin(ps.yaw), 0.0]))
                else:
                    ends.append(np.asarray(ps.center, float) + sgn * 0.5 * ps.L * np.asarray(ps.axis, float))
            piv, d = 0.5 * (ends[0] + ends[1]), ends[1] - ends[0]
            g0 = geo[ks[0]]
            if np.linalg.norm(d) == 0.0:                   # опора из одного элемента нулевой длины
                d = np.array([math.cos(g0.yaw), math.sin(g0.yaw), 0.0]) if g0.planar else np.asarray(g0.axis, float)
            if g0.planar:
                ax = d / np.linalg.norm(d)
                uh = np.cross(np.array([0.0, 0.0, 1.0]), ax)
            else:
                ax, uh, _ = _orthonormal(d, np.asarray(g0.uhat, float))
            yaw_g, pitch_g, roll_g = pose_angles(ax, uh)
            ids = list(dict.fromkeys(str(iid_of[k]) for k in ks))     # склеенные элементы — одна строка
            rows.append([gname, lid, kind, *(repr(float(c)) for c in piv), repr(yaw_g), repr(pitch_g),
                         repr(roll_g), "|".join(ids)])
        return rows

    def _screen_anchor(self, src, groups, iid_of, dframes):
        """Объект привязки экрана: ("undulator", группа) | ("device", рамка вставки) | ("drift", исходный дрейф,
        разрезанный устройством — по его кускам parent) | ("element", k)."""
        s = str(src).strip()
        g = next((g for g in groups if s in (g["gid"], g["name"])), None)
        if g is not None:
            return "undulator", g
        if s in dframes:
            return "device", dframes[s]
        ks = [k for k, i in iid_of.items() if str(i) == s] if s.isdigit() else []
        if not ks:
            try:
                ks = self.find(s)
            except ValueError:
                ks = []
        if not ks:
            # Исходный дрейф, разрезанный устройством (куски с parent = его адрес): экран, привязанный к дрейфу,
            # не должен ломаться оттого, что в дрейф поставили вставку или убрали её. Кадр восстанавливаем от
            # первого куска: его начало, смещение в исходном дрейфе и исходная длина.
            pieces = [k for k, e in enumerate(self.elements) if str(getattr(e, "parent", "") or "") == s]
            if pieces and float(getattr(self.elements[pieces[0]], "_parent_len", 0.0) or 0.0) > 0.0:
                import numpy as np
                e0 = self.elements[pieces[0]]
                P0, (a, u, v), _ = self._walk(upto=pieces[0])
                a = np.asarray(a, float); u = np.asarray(u, float); v = np.asarray(v, float)
                P = np.asarray(P0, float) - float(getattr(e0, "_parent_off", 0.0) or 0.0) * a
                return "drift", dict(P=P, axis=a, uhat=u, vhat=v, length=float(e0._parent_len), ref=s)
        if len(ks) != 1:
            raise ValueError(f"экран: объект привязки {s!r} — " + (
                f"{len(ks)} элементов; нужен один: адрес (SP05.D1), «ИМЯ[k]», instance_id, имя ондулятора или вставки"
                if ks else "не найден (адрес элемента, «ИМЯ[k]», instance_id, имя ондулятора или вставки)"))
        return "element", ks[0]

    def _orbit_point(self, sc, groups, iid_of, dframes):
        """Точка привязки экрана mode=orbit на опорной орбите: (точка, касательная, поперечная, верх, источник в
        машине, вид, угол отбора у изгиба, рад, длина объекта, сдвиг от входа)."""
        import numpy as np
        kind, obj = self._screen_anchor(sc.source, groups, iid_of, dframes)
        if kind == "undulator":
            L = float(obj["length"])
            a, u, v = obj["axis"], obj["uhat"], obj["vhat"]
            off = 0.5 * L if sc.offset_m is None else float(sc.offset_m)
            P = obj["pivot"] if sc.offset_m is None else obj["pivot"] + (off - 0.5 * L) * a
            ref, ext = obj["gid"], 0.0
        elif kind == "device":
            L = float(obj["L"])
            a, u, v = obj["A"], obj["U"], obj["V"]
            off = 0.5 * L if sc.offset_m is None else float(sc.offset_m)
            P = obj["C"] if sc.offset_m is None else obj["P_in"] + off * a
            ref, ext = str(sc.source).strip(), 0.0
        elif kind == "drift":                             # исходный дрейф, разрезанный устройством
            L = float(obj["length"])
            a, u, v = obj["axis"], obj["uhat"], obj["vhat"]
            off = 0.5 * L if sc.offset_m is None else float(sc.offset_m)
            P = obj["P"] + off * a
            ref, ext = obj["ref"], 0.0
        else:
            k = obj
            e = self.elements[k]
            L = float(e.L)
            off = 0.5 * L if sc.offset_m is None else float(sc.offset_m)
            P0, (a, u, v), _ = self._walk(upto=k)
            a, u, v = (np.asarray(x, float) for x in (a, u, v))
            th = float(e.angle)
            if th and L > 0:                                # точка дуги в своей (повёрнутой на TILT) плоскости
                psi = TILT_SIGN * float(e.tilt)
                ue, ve = _rotv(u, a, psi), _rotv(v, a, psi)
                rho, ths = L / th, th * off / L
                P = P0 + rho * (math.sin(ths) * a - (1.0 - math.cos(ths)) * ue)
                a, u, v = (_rotv(w, ve, -ths) for w in (a, u, v))
                ext = abs(ths)
            else:
                P, ext = P0 + off * a, 0.0
            kind = "bend" if (th and e.kind == "dipole") else "element"
            ref = str(iid_of[k]) if k in iid_of else self.addresses()[k]
        if not -1e-12 * max(L, 1.0) <= off <= L * (1.0 + 1e-12):
            raise ValueError(f"экран {sc.name}: offset_m = {off:g} м вне объекта {sc.source} (длина {L:g} м)")
        return np.asarray(P, float), np.asarray(a, float), np.asarray(u, float), np.asarray(v, float), ref, kind, ext, \
            L, off

    def _screen_row(self, sc, groups, iid_of, geo, lid, dframes=None):
        import numpy as np
        f = lambda v: repr(float(v))
        up = np.array([0.0, 0.0, 1.0])
        dist = float(sc.dist_m)
        off_m = 0.0
        if sc.mode == "orbit":
            P, t, ur, vr, src, skind, extract, _, off_m = self._orbit_point(sc, groups, iid_of, dframes or {})
            ut = np.cross(vr, t); ut /= np.linalg.norm(ut)
            d = _rotv(_rotv(t, vr, sc.los_h_mrad * 1e-3), ut, sc.los_v_mrad * 1e-3)
            C = P + sc.dist_m * d
            extract *= 1e3
        elif sc.mode in ("axis", "global"):
            # Источник в режимах axis/global — ондулятор-класс, экземпляр вставки DeviceType (жёсткое тело: ось
            # входа A, центр C, поперечные U/V из device_frames) ИЛИ один элемент (его номинальная рамка: ось и
            # касательная в середине, с поворотом на TILT, как в _orbit_point). Проекция — вдоль оси источника.
            try:
                kind, obj = self._screen_anchor(sc.source, groups, iid_of, dframes or {})
            except ValueError as e:
                raise ValueError(f"экран {sc.name}: {e}") from None
            if kind == "undulator":
                axis, uhat0, vhat, pivot = obj["axis"], obj["uhat"], obj["vhat"], obj["pivot"]
                L_src = float(obj["length"])
                src, skind = obj["gid"], "undulator"
            elif kind == "device":
                axis, uhat0, vhat, pivot = obj["A"], obj["U"], obj["V"], obj["C"]
                L_src = float(obj["L"])
                src, skind = str(sc.source).strip(), "device"
            elif kind == "drift":                          # исходный дрейф (разрезан устройством — по кускам)
                axis, uhat0, vhat = obj["axis"], obj["uhat"], obj["vhat"]
                L_src = float(obj["length"])
                pivot = np.asarray(obj["P"], float) + 0.5 * L_src * np.asarray(axis, float)
                src, skind = obj["ref"], "drift"
            else:                                          # один элемент — рамка в его середине
                k = int(obj)
                e = self.elements[k]
                L = float(e.L)
                L_src = L
                P0, (a, u, v), _ = self._walk(upto=k)
                a, u, v = (np.asarray(x, float) for x in (a, u, v))
                th = float(e.angle)
                if th and L > 0:                           # середина дуги и её касательная (плоскость повёрнута TILT)
                    psi = TILT_SIGN * float(e.tilt)
                    ue, ve = _rotv(u, a, psi), _rotv(v, a, psi)
                    ths = 0.5 * th
                    pivot = P0 + (L / th) * (math.sin(ths) * a - (1.0 - math.cos(ths)) * ue)
                    axis, uhat0, vhat = (_rotv(w, ve, -ths) for w in (a, u, v))
                else:
                    pivot, axis, uhat0, vhat = P0 + 0.5 * L * a, a, u, v
                src, skind = str(sc.source).strip(), "element"
            axis = np.asarray(axis, float); vhat = np.asarray(vhat, float)
            uhat = np.cross(up, axis) if vhat[2] == 1.0 else np.asarray(uhat0, float)
            vup = up if vhat[2] == 1.0 else vhat
            if sc.mode == "global":                        # центр задан явно; экран смотрит на середину источника
                C = np.array([float(sc.gx), float(sc.gy), float(sc.gz)])
                d = C - pivot
                dist = float(np.linalg.norm(d))
                if not dist > 0:
                    raise ValueError(f"экран {sc.name}: центр совпадает с серединой источника")
                d = d / dist
            else:
                if sc.offset_m is not None:                # как в orbit: смещение от ВХОДА источника вдоль его оси
                    pivot = np.asarray(pivot, float) + (float(sc.offset_m) - 0.5 * L_src) * axis
                d = _rotv(_rotv(axis, vup, sc.los_h_mrad * 1e-3), uhat, sc.los_v_mrad * 1e-3)
                C = pivot + sc.dist_m * d
            extract = 0.0
        else:
            src_s = str(sc.source).strip()
            m_k = re.fullmatch(r"(.+?)\[(\d+)\]", src_s)
            nm, kth = (m_k.group(1).strip(), int(m_k.group(2))) if m_k else (src_s, 1)
            order = self._clean_order()                    # «ИМЯ[k]» — k-й вдоль ЧИСТОЙ решётки
            if "." in src_s and not m_k:                   # адрес в ячейке: SP05.SBM
                try:
                    hit = set(self.find(src_s))
                except ValueError:
                    hit = set()
                ks = [k for k in order if k in hit and k in iid_of and self.elements[k].kind == "dipole"
                      and self.elements[k].angle]
            else:
                ks = [k for k in order if k in iid_of and self.elements[k].kind == "dipole" and self.elements[k].angle
                      and (self.elements[k].name == nm or (not m_k and str(iid_of[k]) == nm))]
            if not ks:
                raise ValueError(f"экран {sc.name}: нет изгиба {sc.source!r} (ИМЯ, ИМЯ[k] или instance_id)")
            if not 1 <= kth <= len(ks):
                raise ValueError(f"экран {sc.name}: изгиб {nm} встречается {len(ks)} раз, а запрошен [{kth}]")
            ks = ks[kth - 1:]
            ps = geo[ks[0]]
            xc, yc, yaw, L, ang = float(ps.center[0]), float(ps.center[1]), ps.yaw, ps.L, ps.angle
            th0 = -ang                                     # знак изгиба ядра (θ0 < 0 при изгибе влево)
            rho = L / th0
            if ps.planar:
                axis = np.array([math.cos(yaw), math.sin(yaw), 0.0]); uhat = np.cross(up, axis)
                C0, vb = np.array([xc, yc, 0.0]), up
            else:                                          # плоскость изгиба — своя (TILT): ось вращения — vhat ящика
                axis, uhat, vb = (np.asarray(x, float) for x in ps.box_frame())
                C0 = np.asarray(ps.center, float)
            O = C0 + rho * uhat
            phi = abs(th0) / 2.0 if sc.extract_mrad is None else sc.extract_mrad * 1e-3
            if not (-1e-9 <= phi <= abs(th0) + 1e-9):
                raise ValueError(f"экран {sc.name}: угол отбора {phi * 1e3:.3f} мрад вне дуги {abs(th0) * 1e3:.3f}")
            alpha = -th0 / 2.0 + math.copysign(phi, th0)
            Pp = O + _rotv(C0 - O, vb, alpha)
            t = _rotv(axis, vb, alpha)
            ut = np.cross(vb, t); ut /= np.linalg.norm(ut)
            d = _rotv(_rotv(t, vb, sc.los_h_mrad * 1e-3), ut, sc.los_v_mrad * 1e-3)
            C = Pp + sc.dist_m * d
            src, skind, extract = str(iid_of[ks[0]]), "bend", phi * 1e3
        n0 = -d / np.linalg.norm(d)
        us, vs = _screen_frame(n0)
        n = _rotv(_rotv(n0, vs, sc.tilt_h_mrad * 1e-3), us, sc.tilt_v_mrad * 1e-3)
        us, vs = _screen_frame(n, sc.roll_mrad * 1e-3)
        return [lid, sc.name, src, skind, *(f(x) for x in C), *(f(x) for x in n), *(f(x) for x in us),
                *(f(x) for x in vs), f(sc.width_mm), f(sc.height_mm), sc.mode, f(dist), f(extract),
                f(sc.los_h_mrad), f(sc.los_v_mrad), f(sc.tilt_h_mrad), f(sc.tilt_v_mrad), f(sc.roll_mrad), f(off_m)]

    def is_line(self) -> bool:
        """Открытая линия (порталы) или кольцо: явно `Lattice(..., line=True/False)`, иначе по геометрии
        (`closure()["closed"]`)."""
        if self.line is not None:
            return bool(self.line)
        c = self.closure()
        if not c["closed"] and c["turns"] != 0:
            import warnings
            warnings.warn(f"{self.name}: сумма углов {c['turns']}·2π, но кольцо не замыкается (зазор {c['gap_m']:.3g} м, "
                          f"угол {c['angle_err']:.3g} рад) — считаю открытой линией; если это кольцо — поправьте длины "
                          f"(ондулятор ставят ВМЕСТО дрейфа той же длины) или Lattice(line=False)", stacklevel=2)
        return not c["closed"]

    def portals(self) -> Tuple[float, float]:
        """(start_m, finish_m) линии: от старта (s = 0) до входа первого магнита и от выхода последнего до конца."""
        s, first, last_end = 0.0, None, None
        for e in self.elements:
            if e.kind not in NOT_MAGNETS:
                if first is None:
                    first = s
                last_end = s + e.L
            s += e.L
        if first is None:
            raise ValueError("в решётке нет ни одного элемента кроме дрейфов")
        return float(first), float(s - last_end)

    def passport(self) -> dict:
        volt, harm = self.rf if self.rf else (0.0, 0)
        out = dict(label=self.name, energy_mev=self.energy_mev, rf=(float(volt), int(harm)),
                   superperiods=self.superperiods)
        lead = getattr(self, "_start_lead", None)
        if lead is not None:                               # кольцо со сдвинутым стартом: плоскость ядра — ровно s = 0
            out["start_m"] = float(lead)                   # (finish_m нет — кольцо; иначе — середина стыка)
        elif self.is_line():
            out["start_m"], out["finish_m"] = self.portals()
            tail = 0.0                                     # плоскости поворота за последним магнитом — рамка финиша
            for e in reversed(self.elements):
                if e.kind not in NOT_MAGNETS:
                    break
                if e.kind == "srot":
                    tail += TILT_SIGN * float(e.tilt)
            if tail:
                out["finish_roll"] = tail
        from .model import particle_json
        p = particle_json(getattr(self, "particle", None))
        if p is not None:                                  # частица пучка (не электрон): имя пресета или словарь
            out["particle"] = p
        return out

    def machine(self, lattice_id: int = 900):
        """Machine этой решётки — разбор таблиц `tables()` тем же кодом, что у БД (MemoryRepository)."""
        from .db import MemoryRepository
        tabs = self.tables(lattice_id)
        h = hashlib.sha256(repr(sorted((k, v["header"], v["rows"]) for k, v in tabs.items())).encode()).hexdigest()
        rep = MemoryRepository(tabs, passport={int(lattice_id): self.passport()},
                               label=f"lattice:{self.name}:{h[:16]}")
        m = rep.machine(int(lattice_id))
        dr = self._drift_specs()                           # дрейфы — проектные ориентиры (ядру не нужны)
        return dataclasses.replace(m, drifts=dr, fingerprint="") if dr else m

    @classmethod
    def from_machine(cls, machine, name: Optional[str] = None, nsl: int = 8) -> "Lattice":
        """Машина → решётка конструктора (см. функцию from_machine)."""
        return from_machine(machine, name=name, nsl=nsl)

    @staticmethod
    def read_lte(path: str, line: Optional[str] = None) -> list:
        """Линия .lte elegant → список для конструктора решётки: элементы и супериоды (вложенные LINE верхнего уровня
        главной линии — lt.Cell; плоская линия — одни элементы). line — какая линия (по умолчанию RING/R/LATTICE/
        MACHINE/ALL или последняя объявленная; обёртка из одной линии раскрывается). Энергию и частицу формат .lte не
        хранит — их задаёт конструктор:
            line = lt.Lattice.read_lte("sila26.lte")
            lat = lt.Lattice("sila26", line, energy_mev=ref.p0c_mev, particle=ref.particle)
        Силы элементов — нормированные (как в .lte), от энергии не зависят. Резонаторы RFCA → дрейфы той же длины (ВЧ
        установки — CavitySet; предупреждение с именами); BEAMBEAM — ValueError (его сила зависит от энергии — соберите
        lt.BeamBeam(…, energy_mev=…) в коде); неперенесённые параметры — предупреждение."""
        import warnings
        p = os.fspath(path)
        elems, lines, order = _parse_lte(p)
        nm = line
        if nm is None:
            nm = next((c for c in ("RING", "R", "LATTICE", "MACHINE", "ALL") if c in lines),
                      order[-1] if order else None)
        if nm is None or nm.upper() not in lines:
            raise ValueError(f"{p}: линия {nm!r} не найдена; есть: {', '.join(sorted(lines)) or '—'}")
        names = {t[1:] if t.startswith("-") else t for t in expand_line(nm.upper(), lines, signed=True)}
        bb = sorted(t for t in names if str(elems.get(t, {}).get("type", "")).upper() == "BEAMBEAM")
        if bb:
            raise ValueError(f"{p}: в линии BEAMBEAM {bb} — его сила зависит от энергии пучка; соберите элемент в коде "
                             f"(lt.BeamBeam(…, energy_mev=…)) и вставьте в список линии")
        lat = _from_lte(p, line=nm, energy_mev=6000.0)        # силы нормированные — от энергии не зависят
        if lat.report:
            warnings.warn(f"{p}: не перенесено из .lte: {lat.report}", stacklevel=2)
        cav = [e.name for e in lat.elements if e.kind == "cavity"]
        els = [Drift(e.L, e.name) if e.kind == "cavity" else e for e in lat.elements]
        if cav:
            warnings.warn(f"{p}: резонаторы {sorted(set(cav))} — дрейфами той же длины: ВЧ установки задаётся "
                          f"CavitySet (CavityGroup(тип, места))", stacklevel=2)
        if not lat._cells:
            return els
        out, k = [], 0
        for t, fx, a, b in sorted(lat._cells, key=lambda c: c[2]):
            out += els[k:a]                                # элементы между супериодами — как есть
            c = Cell(t, els[a:b + 1])
            out.append(c.named(fx) if fx is not None and fx != t else c)
            k = b + 1
        return out + els[k:]

    @classmethod
    def load(cls, path: str) -> "Lattice":
        """Решётка из СВОЕГО файла .ssmachine (документ машины: элементы, дрейфы, ячейки, опоры, экраны, устройства,
        энергия, частица — всё внутри; сверить при нужде — после загрузки: lat.energy_mev, lat.particle).
        Чужой формат .lte — отдельным чтением линии и конструктором: lt.Lattice(имя, lt.Lattice.read_lte(путь),
        energy_mev=…, particle=…). Решётка из документа помнит его: пока она не изменена, Facility.save пишет тот же документ (бит в бит —
        повторная разборка таблиц сдвигает длины дрейфов на ~1e-13)."""
        p = os.fspath(path)
        ext = os.path.splitext(p)[1].lower()
        if ext == ".ssmachine":
            from .documents import load_machine
            m = load_machine(p)
            lat = from_machine(m)
            lat._source_doc = (m, lat._signature())
            return lat
        if ext == ".lte":
            raise ValueError(f"{p}: .lte — не файл решётки SynchrotronSim, а линия elegant: прочитайте её отдельно и "
                             f"соберите решётку — lt.Lattice(имя, lt.Lattice.read_lte(путь), energy_mev=…, particle=…)")
        raise ValueError(f"{p}: файл решётки — .ssmachine, а не {ext or 'файл без расширения'} (.lte — "
                         f"lt.Lattice.read_lte)")

    def _signature(self) -> str:
        """Отпечаток содержимого решётки (элементы, ячейки, опоры, экраны, камеры, паспорт, устройства) — для кэша
        Facility и проверки «решётка не менялась после загрузки». Не путь в ядро: сравнивает только «то же ли»."""
        parts = (self.name, self.energy_mev, self.rf, self.superperiods, self.line, repr(self._particle),
                 [(repr(e), getattr(e, "_cav_id", None), getattr(e, "_cav_note", None)) for e in self.elements],
                 self._cells, self.girders, [repr(s) for s in self.screens], sorted(self.aperture_rules.items()),
                 sorted(self._und_type_of.items()), sorted((k, repr(v)) for k, v in self.undulator_types.items()),
                 sorted((k, repr(v)) for k, v in self.cavity_types.items()), repr(self.cavities),
                 repr(getattr(self, "undulators", None)),
                 [(getattr(e, "_device", None)) for e in self.elements], repr(getattr(self, "devices", [])))
        if getattr(self, "_addr_fixed", None) is not None:  # сдвинутый старт: адреса, поза начала, плоскость ядра
            org = self._origin
            parts = parts + (self._addr_fixed, self._start_lead, self._clean_first,
                             sorted((k, repr(v)) for k, v in org.items()) if org else None)
        return hashlib.sha256(repr(parts).encode("utf-8")).hexdigest()

    def instance_addresses(self) -> Dict[str, str]:
        """{instance_id машины machine() (строка): адрес элемента (Lattice.addresses)} — по магнитам (всё, кроме
        дрейфов, резонаторов и поворотов рамки, в порядке решётки; номер = порядок, как в tables). Адреса магнитов
        чистой решётки не меняются от вставки устройств (те занимают дрейфы и получают свои типы) — по ним
        неточности установки (facility.Errors) одинаковы при любой расстановке ондуляторов и резонаторов."""
        A = self.addresses()
        ks = [k for k, e in enumerate(self.elements) if e.kind not in NOT_MAGNETS]
        return {str(i): A[k] for i, k in enumerate(ks, 1)}

    def magnets(self) -> List[Element]:
        """Элементы, ставшие строками Machine (без дрейфов и резонаторов). Номер элемента ядра j — индекс в
        machine_members() (элементы нулевой длины одного вида в одной точке склеиваются в один магнит)."""
        return [e for e in self.elements if e.kind not in NOT_MAGNETS]

    def machine_members(self) -> List[List[Element]]:
        """Элементы решётки по магнитам Machine (индекс — номер элемента ядра j): подряд идущие элементы нулевой
        длины одного вида в одной точке (тот же текст x, y, z строк tables()) — один магнит, как обмотки."""
        out: List[List[Element]] = []
        for k, (j, e) in enumerate(zip(self._machine_index(), self.elements)):
            if e.kind in NOT_MAGNETS:
                continue
            if j == len(out):
                out.append([e])
            else:
                out[j].append(e)
        return out

    def _machine_index(self, poses=None) -> List[int]:
        """Номер элемента ядра у каждого элемента решётки: магнит — его j (склейка нулевой длины — как
        machine_members), не магнит (дрейф, резонатор, поворот) — номер промежутка: перед элементом ядра j."""
        f = lambda v: repr(float(v))
        out, last, j = [], None, -1
        for ps in (poses if poses is not None else self.survey()):
            e = ps.element
            if e.kind in NOT_MAGNETS:
                out.append(j + 1)
                continue
            kind = "dq" if (e.kind == "dipole" and e.k1) else e.kind
            key = (f(ps.center[0]), f(ps.center[1]), "0.0" if ps.planar else f(ps.center[2]), kind)
            if key != last:
                j += 1
            out.append(j)
            last = key
        return out

    def _drift_specs(self):
        """Дрейфы решётки для машины (model.DriftSpec): имя, адрес, длина, промежуток ядра, супериод, проектные
        центр и направление, соседи, родитель (кусок после вставки устройства)."""
        from .model import DriftSpec
        poses = self.survey()
        gap = self._machine_index(poses)
        A = self.addresses()
        cell_of = {}
        if self._cells:
            for c in self.cells():
                for k in c["members"]:
                    cell_of[k] = c["name"]
        n = len(self.elements)
        out = []
        for k, (ps, e) in enumerate(zip(poses, self.elements)):
            if e.kind != "drift":
                continue
            out.append(DriftSpec(name=str(e.name), address=A[k], length=float(e.L), gap=int(gap[k]),
                                 cell=cell_of.get(k, ""), center=tuple(float(v) for v in ps.center),
                                 yaw=float(ps.yaw), pitch=float(ps.pitch),
                                 prev=A[k - 1] if k > 0 else "", next=A[k + 1] if k + 1 < n else "",
                                 parent=str(getattr(e, "parent", "") or ""),
                                 parent_dev=str(getattr(e, "_parent_dev", "") or ""),
                                 device=str(getattr(e, "_device", "") or "")))
        return tuple(out)

    def apply_match(self, result, deltas: Optional[Dict[str, float]] = None) -> "Lattice":
        """Перенести найденные подгонкой (`synchrotronsim.match`) приращения в элементы решётки. Ручки —
        `element.<тип>.<атр>` (все элементы типа) или `element.#j.<атр>` (магнит j); атрибуты: k1, k2, k3, b<n>/a<n>
        (мультиполь MAD-X), hkick, vkick. Приращения — в тех же нормированных единицах, что силы элементов.
        Элементы одного типа — общие объекты в списке (cell * n), поэтому меняются вместе, как семейство."""
        import re as _re
        d = dict(deltas if deltas is not None else result.deltas)
        mags = self.magnets()
        members = self.machine_members()                   # #j — номер элемента ядра (с учётом склейки)
        for name, dv in d.items():
            m = _re.fullmatch(r"element\.(.+)\.([A-Za-z_]\w*)", name)
            if not m:
                raise ValueError(f"ручка {name}: в решётку переносятся только element.<тип|#j>.<атр>")
            sel, attr = m.group(1), m.group(2)
            if sel.startswith("#"):
                targets = [members[int(sel[1:])][0]]      # склеенный магнит — сила суммарная: Δ первому
            else:
                targets = list({id(e): e for e in mags if e.dev == sel}.values())
                if not targets:
                    raise ValueError(f"ручка {name}: элементов типа {sel} в решётке нет")
            for e in targets:
                mp = _re.fullmatch(r"([ba])(\d+)", attr)
                if attr in ("k1", "k2", "k3", "hkick", "vkick"):
                    setattr(e, attr, getattr(e, attr) + float(dv))
                elif mp:
                    n = int(mp.group(2))
                    if mp.group(1) == "b" and n in (1, 2, 3) and e.L > 0:
                        setattr(e, f"k{n}", getattr(e, f"k{n}") + float(dv))
                    else:
                        tab = e.knl if mp.group(1) == "b" else e.ksl
                        tab[n] = tab.get(n, 0.0) + float(dv)
                else:
                    raise ValueError(f"ручка {name}: атрибут {attr} в решётку не переносится")
        return self

    def save(self, path: str, lattice_id: int = 900, **kw) -> str:
        """Документ машины `.ssmachine` (synchrotronsim.documents) — для Colab/Linux и хранилища ревизий."""
        from .documents import save_machine
        if getattr(self, "_addr_fixed", None) is not None:
            raise ValueError(f"{self.name}: решётка со сдвинутым стартом (Facility(start=…)) в документ не пишется — "
                             f"адреса и ячейки чистой решётки в нём потерялись бы; сохраняйте установку "
                             f"Facility.save (чистая решётка + плоскость старта)")
        return save_machine(self.machine(lattice_id), path, **kw)

    def save_json(self, path: str, lattice_id: int = 900, **kw) -> str:
        """Сохранить JSON-конверт машины отдельным файлом (без сжатия). Возврат — путь файла."""
        from .documents import save_machine_json
        if getattr(self, "_addr_fixed", None) is not None:
            raise ValueError(f"{self.name}: решётка со сдвинутым стартом (Facility(start=…)) в документ не пишется — "
                             f"адреса и ячейки чистой решётки в нём потерялись бы; сохраняйте установку "
                             f"Facility.save (чистая решётка + плоскость старта)")
        return save_machine_json(self.machine(lattice_id), path, **kw)

    def save_csv(self, path: str, lattice_id: int = 900, **kw) -> str:
        """Сохранить CSV таблиц машины отдельным файлом (без сжатия; «;», UTF-8 BOM, колонка table).
        Возврат — путь файла."""
        from .documents import save_machine_csv
        if getattr(self, "_addr_fixed", None) is not None:
            raise ValueError(f"{self.name}: решётка со сдвинутым стартом (Facility(start=…)) в документ не пишется — "
                             f"адреса и ячейки чистой решётки в нём потерялись бы; сохраняйте установку "
                             f"Facility.save (чистая решётка + плоскость старта)")
        return save_machine_csv(self.machine(lattice_id), path, **kw)

    def save_text(self, path: str, lattice_id: int = 900, **kw):
        """Два несжатых текстовых файла вместо .ssmachine: <path>.json (конверт) и <path>.csv (таблицы).
        CSV — разделитель «;», UTF-8 с BOM для Excel, колонка table (instances/elements/…). Возврат
        (путь json, путь csv); читается обратно documents.load_machine_text(путь)."""
        from .documents import save_machine_text
        if getattr(self, "_addr_fixed", None) is not None:
            raise ValueError(f"{self.name}: решётка со сдвинутым стартом (Facility(start=…)) в документ не пишется — "
                             f"адреса и ячейки чистой решётки в нём потерялись бы; сохраняйте установку "
                             f"Facility.save (чистая решётка + плоскость старта)")
        return save_machine_text(self.machine(lattice_id), path, **kw)

    def write_tables(self, folder: str, lattice_id: int = 900) -> str:
        """Таблицы решётки CSV-файлами в folder/tables (рабочая папка: CppRing(ws=folder + os.sep), сервер,
        open_db(overlay=folder/tables)). Возврат пути к tables."""
        import csv
        tb = os.path.join(folder, "tables")
        os.makedirs(tb, exist_ok=True)
        for name, t in self.tables(lattice_id).items():
            with io.open(os.path.join(tb, name + ".csv"), "w", encoding="utf-8", newline="") as fh:
                w = csv.writer(fh, delimiter=";")
                w.writerow(t["header"]); w.writerows(t["rows"])
        return tb

    def straights(self, min_length: float = 1.0) -> List[dict]:
        """Справочник пустых промежутков — подряд идущие дрейфы общей длиной ≥ min_length, м, по ходу пучка:
        drifts — адреса этих дрейфов (ориентиры мест устройств и плоскости старта: at=адрес); i_first/i_last —
        индексы крайних дрейфов в self.elements, s_start/s_end — края по пути, м, length, left/right — соседние
        элементы (адреса). У кольца промежуток через начало отсчёта (дрейфы в конце и в начале списка) — один
        промежуток, последний по номеру (wrap=True): s_start — его вход в конце кольца, s_end — выход за s = 0.
        id (S01, S02…) — порядковый номер: место им задать можно (устаревшее), но номер сдвигается при правке
        решётки — указывайте адрес дрейфа."""
        els = self.elements
        n = len(els)
        s_in, s = [], 0.0
        for e in els:
            s_in.append(s)
            s += e.L
        C = s
        runs, i = [], 0
        while i < n:
            if els[i].kind == "drift":
                j = i
                while j + 1 < n and els[j + 1].kind == "drift":
                    j += 1
                runs.append((i, j))
                i = j + 1
            else:
                i += 1
        wrap = None
        if len(runs) >= 2 and runs[0][0] == 0 and runs[-1][1] == n - 1 and not self.is_line():
            wrap = (runs.pop(), runs.pop(0))                  # (в конце списка, в начале списка)
        A = self.addresses()
        name = lambda k: A[k] if 0 <= k < n else None
        out = []
        for a, b in runs:
            L = sum(els[k].L for k in range(a, b + 1))
            if L >= min_length:
                out.append(dict(i_first=a, i_last=b, s_start=s_in[a], s_end=s_in[a] + L, length=L,
                                left=name(a - 1), right=name(b + 1), wrap=False,
                                drifts=[A[k] for k in range(a, b + 1)]))
        if wrap:
            (a1, b1), (a2, b2) = wrap
            L1 = sum(els[k].L for k in range(a1, b1 + 1))
            L2 = sum(els[k].L for k in range(a2, b2 + 1))
            if L1 + L2 >= min_length:
                out.append(dict(i_first=a1, i_last=b2, s_start=s_in[a1], s_end=L2, length=L1 + L2,
                                left=name(a1 - 1), right=name(b2 + 1), wrap=True, pieces=((a1, b1), (a2, b2)),
                                drifts=[A[k] for k in list(range(a1, b1 + 1)) + list(range(a2, b2 + 1))]))
        for k, d in enumerate(out, 1):
            d["id"] = f"S{k:02d}"
        return [{"id": d.pop("id"), **d} for d in out]

    def with_undulators(self, placements, types, min_length: float = 1.0) -> "Lattice":
        """Новая решётка с ондуляторами в пустых местах (сама решётка не меняется). placements — путь к
        список словарей {name, type, at, offset, gap[, on]} (манифест — UndulatorGroup.read_places): at — место, как у
        with_devices (адрес дрейфа-ориентира или start); offset — ЦЕНТР устройства от входа ориентира по ходу
        пучка, м, или "center"; gap — зазор, мм (None — опорный). types — UndulatorType, их список или {имя: тип}.
        Устройство обязано поместиться в пустой участок (иначе ValueError). Результат: .undulators — [{name, id
        (und_NN — номер вдоль кольца), type, at, offset, gap}],
        .undulator_gaps — {имя: зазор}; зазоры ставятся в ядро — lat.set_undulator_gaps(ring) (по манифесту) или
        lat.set_undulator_gaps(ring, {"U05": 8.0, …}). Типов в машине — сколько угодно: машина (machine(),
        .ssmachine) несёт тип каждого ондулятора (таблица undulator_types), ручка зазора и излучение — по типу
        ЭТОГО ондулятора. Общая модель undulator_sr.P (потребители без типов) ставится по типу, только если он
        один; при нескольких типах она не меняется. Частный случай with_devices(undulators=…).

        Устаревшее (работает как прежде): установку собирайте объектами — Facility(lattice,
        undulators=UndulatorSet([UndulatorGroup(тип, места)]), …).build() / .ring()."""
        return self.with_devices(undulators=placements, types=types, min_length=min_length)

    def _drift_run(self, k: int):
        """Пустой участок вокруг дрейфа k: подряд идущие дрейфы (любой не дрейф, и нулевой длины — BPM, — его
        граница; через конец списка не продолжается). Возврат (индексы, входы от начала участка, длина)."""
        els = self.elements
        a = b = k
        while a - 1 >= 0 and els[a - 1].kind == "drift":
            a -= 1
        while b + 1 < len(els) and els[b + 1].kind == "drift":
            b += 1
        ks = list(range(a, b + 1))
        ent, acc = [], 0.0
        for i in ks:
            ent.append(acc)
            acc += els[i].L
        return ks, ent, acc

    def _place(self, at, min_length: float, st: Dict[str, dict]) -> dict:
        """Место установки устройства по ИСХОДНОЙ решётке: адрес дрейфа (ориентир — его вход; устройство может
        заходить в соседние дрейфы того же пустого участка) | start (s = 0) | id промежутка (устаревшее, S05).
        Возврат {label, kind, center (сдвиг "center"), parts: [{ks, ent, length, off}]} — off: вход участка в
        координатах места (0 — вход ориентира)."""
        els = self.elements
        s = "start" if at is None or str(at).strip() == "" else str(at).strip()
        if s.lower() == "start":
            if not els or els[0].kind != "drift":
                raise ValueError(f"место start: решётка начинается не с дрейфа ({els[0].name if els else 'пусто'}) — "
                                 f"устройство входом в s = 0 не поставить; начните решётку дрейфом или укажите "
                                 f"адрес дрейфа")
            ks, ent, L = self._drift_run(0)
            return dict(label="start", kind="start", center=L / 2.0, parts=[dict(ks=ks, ent=ent, length=L, off=0.0)])
        if s in st:                                        # устаревшее: номер промежутка Lattice.straights()
            d = st[s]
            if d["wrap"]:
                (a1, b1), (a2, b2) = d["pieces"]
                k1, e1, L1 = self._drift_run(a1)
                k2, e2, L2 = self._drift_run(a2)
                return dict(label=s, kind="straight", center=d["length"] / 2.0,
                            parts=[dict(ks=k1, ent=e1, length=L1, off=0.0), dict(ks=k2, ent=e2, length=L2, off=L1)])
            ks, ent, L = self._drift_run(d["i_first"])
            return dict(label=s, kind="straight", center=d["length"] / 2.0,
                        parts=[dict(ks=ks, ent=ent, length=L, off=0.0)])
        try:
            found = self.find(s)
        except ValueError:
            raise ValueError(f"место {s!r}: в решётке нет дрейфа с таким адресом (пример: SP05.DR_03.1; список — "
                             f"Lattice.addresses(), пустые участки — Lattice.straights()); start — вход в s = 0") from None
        if len(found) != 1:
            raise ValueError(f"место {s!r}: адрес указывает на {len(found)} элементов — нужен один дрейф "
                             f"(SP05.DR_20, DR_20[3])")
        k = found[0]
        if els[k].kind != "drift":
            raise ValueError(f"место {s!r}: элемент {els[k].name} — {els[k].kind}, а не дрейф; устройство ставится в "
                             f"дрейф (соседние дрейфы: Lattice.addresses())")
        ks, ent, L = self._drift_run(k)
        i = ks.index(k)
        return dict(label=s, kind="drift", center=float(els[k].L) / 2.0,
                    parts=[dict(ks=ks, ent=ent, length=L, off=-ent[i])])

    def with_devices(self, undulators=None, cavities=None, types=(), min_length: float = 1.0,
                     devices=None) -> "Lattice":
        """Новая решётка с устройствами (сама решётка не меняется): ондуляторы (список {name, type, at, offset,
        gap[, on]}), резонаторы (список {name, type, at, offset, volt, phase[, on]}) и устройства из произвольных
        элементов (список {name, type, at, offset[, field][, on]}); манифесты читаются отдельно (Group.read_places). types — UndulatorType, CavityType и
        DeviceType (один, список или {имя: тип}). ВСЕ места разрешаются по ИСХОДНОЙ решётке (адреса не съезжают от соседних вставок).
        Место at — ориентир:
          адрес дрейфа (SP05.DR_03.1, DR_20[3] — Lattice.find, ровно один дрейф): offset — центр устройства от ВХОДА
            этого дрейфа по ходу пучка, м (может быть отрицательным), "center" (по умолчанию) — середина дрейфа;
            устройство может заходить в соседние дрейфы того же пустого участка (до любого не дрейфа, BPM тоже) —
            например, промежуток из двух половин на стыке супериодов: at="SP02.DR_01.1", offset=0.0 — его центр;
          start — вход устройства в s = 0 (первые дрейфы решётки; offset по умолчанию L/2);
          устаревшее: id промежутка Lattice.straights() (S05; offset — от входа промежутка).
        Несколько устройств в одном участке — можно, если не перекрываются (иначе ValueError с именами). Дрейфы,
        которые устройства не задели, остаются как есть (имена и адреса прежние); задетые режутся на куски
        <имя>_DA (перед устройством) и <имя>_DB (после), у куска — атрибут parent: адрес исходного дрейфа.
        Ондуляторы — как with_undulators (.undulators, .undulator_gaps, типы в машине). Резонаторы: имя из
        манифеста = cavity_id машины (ручка rf.<имя>.volt|phase|harmonic); фаза не задана — доля общего ВЧ кольца:
        Lattice.rf = (Σ V долей, h), h — из типа (частота → кратность по длине и частице; тип без частоты — h
        прежнего rf), разные h у долей — ValueError; фаза задана — свои V, φ, h (h типа; нет — общая).
        Результат .cavities — [{name, type, at, offset, volt, phase, harmonic, own, s}] по положению, .cavity_types.
        Устройства DeviceType: у экземпляра свои копии элементов, адрес — <экземпляр>.<имя элемента>; результат
        .devices — [{name, type, at, offset, s}] (s — центр по пути), .device_types.
        Ячейки, опоры, экраны и камеры переносятся.

        Устаревшее как путь пользователя (работает как прежде; Facility.build вызывает его сам): установку
        собирайте объектами — Facility(lattice, undulators=UndulatorSet…, cavities=CavitySet…, screens=…)."""
        if getattr(self, "_addr_fixed", None) is not None:
            raise ValueError(f"{self.name}: устройства ставятся на ЧИСТУЮ решётку (места S01…, адреса — по ней), а "
                             f"эта — со сдвинутым стартом; Facility(lattice, …, start=…) делает это сам")
        if isinstance(types, (UndulatorType, CavityType, DeviceType)):
            types = [types]
        if isinstance(types, dict):
            types = list(types.values())
        u_types = {t.name: t for t in types if isinstance(t, UndulatorType)}
        c_types = {t.name: t for t in types if isinstance(t, CavityType)}
        d_types = {t.name: t for t in types if isinstance(t, DeviceType)}
        for what, v in (("undulators", undulators), ("cavities", cavities), ("devices", devices)):
            if isinstance(v, (str, os.PathLike)):
                raise TypeError(f"with_devices: {what} — список записей мест, а не путь (манифест читается отдельно: "
                                f"UndulatorGroup/CavityGroup/DeviceGroup.read_places(путь))")
        drows = [r for r in (_norm_row(p, _DEV_KEYS, "устройство") for p in (devices or ())) if r.get("on", True)]
        for p in drows:
            if p.get("type") not in d_types:
                raise ValueError(f"{p.get('name')}: тип устройства {p.get('type')!r} не задан (есть: "
                                 f"{', '.join(d_types) or '—'})")
            if not _DEV_NAME.fullmatch(str(p["name"])):
                raise ValueError(f"устройство {p['name']!r}: имя — буквы, цифры, _ (с буквы): оно — начало адресов "
                                 f"его элементов")
        rows = [r for r in (_norm_row(p, _UND_KEYS, "ондулятор") for p in (undulators or ())) if r.get("on", True)]
        crows = [r for r in (_norm_row(p, _CAV_KEYS, "резонатор") for p in (cavities or ())) if r.get("on", True)]
        st = {d["id"]: d for d in self.straights(min_length)}
        for p in rows:
            if p["type"] not in u_types:
                raise ValueError(f"{p['name']}: тип ондулятора {p['type']!r} не задан (есть: {', '.join(u_types)})")
        for p in crows:
            if p["type"] not in c_types:
                raise ValueError(f"{p['name']}: тип резонатора {p['type']!r} не задан (есть: {', '.join(c_types)})")
        kinds = {p["type"] for p in rows}
        one_type = len(kinds) == 1                         # общая модель undulator_sr.P — только при одном типе
        for tn in kinds:
            if callable(u_types[tn].gap_law):
                raise ValueError(f"{tn}: закон зазора-функция в машину не пишется — задайте таблицей "
                                 f"(UndulatorType.tabulated(зазоры))")
        names = [p["name"] for p in rows]
        if len(set(names)) != len(names):
            raise ValueError("имена ондуляторов в манифесте повторяются")
        cnames = [p["name"] for p in crows]
        if len(set(cnames)) != len(cnames):
            raise ValueError("имена резонаторов в манифесте повторяются")
        both = sorted(set(names) & set(cnames))
        if both:
            raise ValueError(f"имена ондуляторов и резонаторов совпадают: {', '.join(both)}")
        dnames = [p["name"] for p in drows]
        dup = sorted({n for n in dnames if dnames.count(n) > 1} | (set(dnames) & (set(names) | set(cnames)))
                     | (set(dnames) & {getattr(e, "_device", None) for e in self.elements}))
        if dup:
            raise ValueError(f"имена устройств повторяются (между собой, с ондуляторами, резонаторами или уже "
                             f"вставленными): {', '.join(dup)}")
        cells_now = {c["name"] for c in self.cells()} if self._cells else set()
        clash = sorted(set(dnames) & cells_now)
        if clash:
            raise ValueError(f"имена устройств совпадают с супериодами: {', '.join(clash)} — адреса были бы двусмысленны")
        old_cav = {getattr(e, "_cav_id", None) or e.name for e in self.elements if e.kind == "cavity"}
        dup = sorted(old_cav & set(cnames))
        if dup:
            raise ValueError(f"резонаторы {', '.join(dup)} в решётке уже есть")
        cavity_mode(crows, c_types)                        # один режим ВЧ на кольцо
        for p in crows:                                    # идеальный: V и φ манифеста хранятся у набора, не действуют
            if c_types[p["type"]].kind == "ideal":
                p["volt"], p["phase"] = None, None
        # ---- ВЧ: кратности резонаторов (частота → кратность по длине ИСХОДНОЙ решётки; вставка её не меняет)
        C, E, part = self.length, self.energy_mev, self._particle
        h_old = float(self.rf[1]) if self.rf and self.rf[1] else None
        shared_old = [e for e in self.elements if e.kind == "cavity" and not e.cav_own and e.crab_deg is None]
        h_of = {}
        harm_of_main = lambda t: t.order is not None and t.kind != "ideal"   # гармоника основной ВЧ (у идеального h=1)
        for p in crows:
            t = c_types[p["type"]]
            if not harm_of_main(t):
                h_of[p["name"]] = t.harmonic_in(C, E, part)
        hs = {h_of[p["name"]] for p in crows if p.get("phase") is None and h_of.get(p["name"]) is not None}
        if len(hs) > 1:
            lst = ", ".join(f"{p['name']} h = {h_of[p['name']]:g}" for p in crows
                            if p.get("phase") is None and h_of.get(p["name"]) is not None)
            raise ValueError(f"доли общего ВЧ на разных кратностях ({lst}) — у долей кратность одна; резонатор на "
                             f"другой частоте — со своими параметрами (phase_deg в манифесте)")
        h_main = next(iter(hs)) if hs else h_old
        if hs and shared_old and h_old is not None and h_main != h_old:
            raise ValueError(f"в решётке уже есть доли общего ВЧ на кратности h = {h_old:g}, а новые — на "
                             f"h = {h_main:g}")
        for p in crows:
            t = c_types[p["type"]]
            if harm_of_main(t):
                h_of[p["name"]] = t.harmonic_in(C, E, part, h_main=h_main)
            if p.get("phase") is None and h_of[p["name"]] is None and h_main is None:
                raise ValueError(f"{p['name']}: доля общего ВЧ, а кратности нет ни у типа {t.name}, ни у решётки "
                                 f"(Lattice.rf)")
            if p.get("phase") is None and harm_of_main(t) and h_of[p["name"]] != h_main:
                raise ValueError(f"{p['name']}: тип {t.name} — гармоника {t.order} основной ВЧ; долей общего ВЧ "
                                 f"быть не может — задайте phase_deg (свои параметры)")
            v = p.get("volt") if p.get("volt") is not None else t.volt_mv
            if t.kind == "ideal":                          # напряжение не нужно: δ после резонатора задана
                v = 0.0
            if v is None:
                raise ValueError(f"{p['name']}: напряжение не задано ни в манифесте, ни у типа {t.name}")
            p["_V"] = float(v)
        # ---- места и устройства
        order_t = list(dict.fromkeys(list(self._und_type_of.values()) + [p["type"] for p in rows]))
        suffix = {tn: ("" if k == 0 else f"_{k + 1}") for k, tn in enumerate(order_t)}
        devs = []                                          # {name, run, lo, c, Ld, home, els}
        for kind, src in (("und", rows), ("cav", crows), ("dev", drows)):
            for p in src:
                pl = self._place(p.get("at"), min_length, st)
                if kind == "dev":
                    t = d_types[p["type"]]
                    dev = t.instance_elements(p["name"], self.energy_mev, self._particle)   # опора решётки
                elif kind == "und":
                    t = u_types[p["type"]]
                    dev = t.elements(self.energy_mev, group=p["name"], set_model=one_type,
                                     dev_suffix=suffix[p["type"]], particle=self._particle)
                else:
                    t = c_types[p["type"]]
                    own = p.get("phase") is not None
                    e = Cavity(p["name"], t.L, volt_mv=p["_V"], phase_deg=p.get("phase"),
                               harmonic=(h_of[p["name"]] if own else None), own=own, device=t.name)
                    e._cav_id = str(p["name"])                 # id машины = имя манифеста (tables)
                    e._cav_note = f"type={t.name};L={t.L!r}"   # тип и длина — в note таблицы (from_machine)
                    dev = [e]
                Ld = t.length
                off = p.get("offset")
                if off is None:
                    off = "center" if (kind in ("und", "dev") or pl["kind"] != "start") else Ld / 2.0
                c = pl["center"] if off == "center" else float(off)
                parts = pl["parts"]
                L_all = sum(q["length"] for q in parts)
                tol = 1e-12 * max(1.0, L_all)
                if len(parts) == 1:
                    q = parts[0]
                elif c + Ld / 2.0 <= parts[1]["off"] + tol:
                    q = parts[0]
                elif c - Ld / 2.0 >= parts[1]["off"] - tol:
                    q = parts[1]
                else:
                    raise ValueError(f"{p['name']}: устройство пересекает начало кольца s = 0 (промежуток "
                                     f"{pl['label']}) — сдвиньте его или начните кольцо в другом месте")
                c_run = c - q["off"]                       # центр в координатах пустого участка
                lo = c_run - Ld / 2.0
                if lo < -tol or q["length"] - c_run - Ld / 2.0 < -tol:
                    first, last = self.address(q["ks"][0]), self.address(q["ks"][-1])
                    span = first if first == last else f"{first} … {last}"
                    raise ValueError(f"{p['name']}: устройство {Ld:g} м с центром {c:g} м от входа {pl['label']} не "
                                     f"помещается в пустой участок {span} ({q['length']:g} м): центр — от "
                                     f"{q['off'] + Ld / 2:g} до {q['off'] + q['length'] - Ld / 2:g} м от входа "
                                     f"{pl['label']}")
                home = next((i for i, (k0, e0) in enumerate(zip(q["ks"], q["ent"]))
                             if lo < e0 + self.elements[k0].L - tol), len(q["ks"]) - 1)
                p["_place"], p["_c"] = pl, c
                devs.append(dict(name=p["name"], run=q["ks"][0], ent=q["ent"], ks=q["ks"], lo=lo, c=c_run, Ld=Ld,
                                 home=home, els=dev, tol=tol))
        # ---- вставка: дрейфы, которые устройство не задело, остаются как есть (имена, адреса); задетые режутся на
        # куски (<устройство>_DA перед ним, <устройство>_DB после), кусок помнит исходный дрейф (parent — адрес)
        by_run: Dict[int, list] = {}
        for d in devs:
            by_run.setdefault(d["run"], []).append(d)
        for r0, ds in by_run.items():
            ds.sort(key=lambda d: (d["lo"], d["lo"] + d["Ld"]))
            for d0, d1 in zip(ds, ds[1:]):
                gap = d1["lo"] - (d0["lo"] + d0["Ld"])
                if gap < -d1["tol"]:
                    raise ValueError(f"{d0['name']} и {d1['name']} перекрываются на {-gap:.6g} м — разнесите их "
                                     f"(центры, длины)")
        pos_in_run = {}                                    # дрейф → (участок, номер в участке)
        for r0, ds in by_run.items():
            for i, k0 in enumerate(ds[0]["ks"]):
                pos_in_run[k0] = (r0, i)
        A_old = self.addresses() if devs else []
        new, first_new, last_new = [], {}, {}
        for k, e in enumerate(self.elements):
            if k not in pos_in_run:
                first_new[k] = last_new[k] = len(new)
                new.append(e)
                continue
            r0, i = pos_in_run[k]
            ds = by_run[r0]
            ent0 = ds[0]["ent"][i]
            ent1 = ent0 + e.L
            homed = [d for d in ds if d["home"] == i]
            cont = [d for d in ds if d["home"] < i and d["lo"] + d["Ld"] > ent0 + d["tol"]]
            if not homed and not cont:
                first_new[k] = last_new[k] = len(new)
                new.append(e)
                continue
            mine = []                                      # куски этого дрейфа — по ним граница супериода (устройство

            def piece(L, name, p0):                        # на стыке супериодов — вне обоих, как прежде)
                pc = Drift(L, name)
                pc.parent, pc._parent_dev = A_old[k], e.dev
                pc._parent_len = float(e.L)                # исходный дрейф: длина (для экранов, привязанных к
                pc._parent_off = float(p0 - ent0)          # дрейфу) и смещение куска от его начала
                mine.append(len(new))
                new.append(pc)
            prev = cont[-1] if cont else None
            for d in homed:
                gap = d["lo"] - ent0 if prev is None else d["lo"] - (prev["lo"] + prev["Ld"])
                if gap > 0:
                    piece(gap, f"{d['name']}_DA" if prev is None else f"{prev['name']}_DB",
                          ent0 if prev is None else prev["lo"] + prev["Ld"])
                new.extend(d["els"])
                prev = d
            if prev is not None and prev["lo"] + prev["Ld"] <= ent1 + prev["tol"]:
                tail = ent1 - prev["c"] - prev["Ld"] / 2.0
                if tail > 0:
                    piece(tail, f"{prev['name']}_DB", prev["lo"] + prev["Ld"])
            if len(mine) == 1 and abs(new[mine[0]].L - e.L) <= ds[0]["tol"]:
                new[mine[0]] = e                           # дрейф цел (устройство нулевой длины на его краю) —
            if mine:                                       # остаётся сам собой: имя и адрес прежние
                first_new[k], last_new[k] = mine[0], mine[-1]
        old_to_new = first_new
        out = Lattice(self.name, new, energy_mev=self.energy_mev, rf=self.rf, superperiods=self.superperiods,
                      report=self.report, line=self.line, particle=self._particle)
        out.screens = list(self.screens)
        out.aperture_rules = dict(self.aperture_rules)
        out.girders = [(g, [old_to_new[i] for i in ks if i in old_to_new]) for g, ks in self.girders]
        out._cells = []                                    # ячейки: границы по элементам и кускам дрейфов
        for (t, fx, a, b), c in zip(self._cells, self.cells() if self._cells else []):   # (дрейф, целиком
            fs = [first_new[i] for i in c["members"] if i in first_new]                   # занятый устройством, —
            ls = [last_new[i] for i in c["members"] if i in last_new]                     # нет); имя — прежнее
            if fs:
                out._cells.append([t, c["name"], fs[0], ls[-1]])
        out.undulator_types = dict(self.undulator_types)
        out._und_type_of = dict(self._und_type_of)
        out.cavity_types = dict(getattr(self, "cavity_types", {}))
        out.device_types = dict(getattr(self, "device_types", {}))
        dev_rec = [dict(d) for d in getattr(self, "devices", []) or []]
        if drows:                                          # устройства DeviceType: опись по положению (центр по пути)
            s_lo, s_ = {}, 0.0
            for e in new:
                nm = getattr(e, "_device", None)
                if nm is not None and nm not in s_lo:
                    s_lo[nm] = s_
                s_ += e.L
            for p in drows:
                t = d_types[p["type"]]
                fv = t.field if p.get("field") is None else _field_value(p["field"], f"устройство {p['name']}")
                if fv != 1.0 and not t.has_bends:
                    raise ValueError(f"устройство {p['name']}: field — множитель поля изгибов, а у типа {t.name} их нет")
                dev_rec.append(dict(name=p["name"], type=t.name, at=p["_place"]["label"], offset=p["_c"],
                                    s=s_lo[p["name"]] + t.length / 2.0, field=fv))
                out.device_types[t.name] = t
            dev_rec.sort(key=lambda d: d["s"])
        out.devices = dev_rec
        if rows:
            # номер вдоль кольца: порядок вставленных устройств по положению
            pos = {}
            for kk, e in enumerate(new):
                if e.group and e.group in names and e.group not in pos:
                    pos[e.group] = kk
            order = sorted(names, key=lambda nm: pos[nm])
            by = {p["name"]: p for p in rows}
            out.undulators = [dict(name=nm, id=f"und_{i:02d}", type=by[nm]["type"], at=by[nm]["at"],
                                   offset=by[nm]["offset"], gap=(by[nm]["gap"] if by[nm].get("gap") is not None
                                                                 else u_types[by[nm]["type"]].gap_ref))
                              for i, nm in enumerate(order, 1)]
            for p in rows:
                out.undulator_types[p["type"]] = u_types[p["type"]]
                out._und_type_of[p["name"]] = p["type"]
        else:
            out.undulators = [dict(u) for u in getattr(self, "undulators", [])]
        out.undulator_gaps = {u["name"]: u["gap"] for u in out.undulators}
        # резонаторы: ВЧ кольца и опись
        cav = [dict(c) for c in getattr(self, "cavities", [])]
        if crows:
            if any(p.get("phase") is None for p in crows):
                vs = sum(e.volt_mv for e in new if e.kind == "cavity" and not e.cav_own and e.crab_deg is None)
                out.rf = (float(vs), int(round(h_main)))
            s_of, s = {}, 0.0
            for e in new:
                if e.kind == "cavity" and getattr(e, "_cav_id", None) in cnames:
                    s_of[e._cav_id] = s + e.L / 2.0
                s += e.L
            for p in crows:
                own = p.get("phase") is not None
                cav.append(dict(name=p["name"], type=p["type"], at=p["_place"]["label"], offset=p["_c"],
                                volt=p["_V"], phase=p.get("phase"),
                                harmonic=(h_of[p["name"]] if own or h_of[p["name"]] is not None else h_main),
                                own=own, s=s_of[p["name"]]))
                out.cavity_types[p["type"]] = c_types[p["type"]]
            cav.sort(key=lambda c: c["s"])
        out.cavities = cav
        return out

    @staticmethod
    def _split_drift(name, a, b, dev):
        """Дрейф a + устройство + дрейф b (нулевые дрейфы не ставятся)."""
        return ([Drift(a, f"{name}_DA")] if a > 0 else []) + list(dev) + ([Drift(b, f"{name}_DB")] if b > 0 else [])

    def _with_start(self, k: int, u: float = 0.0) -> "Lattice":
        """То же кольцо, начатое в плоскости на u метров за входом элемента k (u > 0 — только внутри дрейфа: он
        режется на два, кусок до плоскости уходит в конец оборота). Путь пользователя — Facility(…, start=StartPlane(…)).
        Сохраняют смысл: адреса (явный список — адреса чистой решётки, кусок дрейфа — адрес дрейфа), ячейки (имена
        прежние; разрезанная плоскостью — i_first > i_last), опоры (порядок и члены по ходу пучка), экраны (источник
        und_NN → имя ондулятора, instance_id изгиба → «ИМЯ[k]» по чистой решётке), ондуляторы (опись — по новому
        порядку, und_NN — номер вдоль НОВОГО кольца, как у ядра), резонаторы (s — от плоскости). Обход геометрии
        начинается в позе плоскости по этой решётке (координаты зала те же), плоскость ядра — ровно в s = 0
        (паспорт start_m: путь от плоскости до входа первого магнита)."""
        import numpy as np
        if getattr(self, "_addr_fixed", None) is not None:
            raise ValueError(f"{self.name}: старт уже сдвинут — сдвигайте от чистой решётки (Facility(start=…))")
        els = self.elements
        n = len(els)
        k, u = int(k), float(u)
        if not 0 <= k < n:
            raise ValueError(f"плоскость старта: элемент {k} вне решётки (0…{n - 1})")
        if self.is_line():
            raise ValueError(f"{self.name}: открытая линия — старт у неё всегда на входе (порталы start_m/finish_m)")
        if any(e.kind == "srot" for e in els):
            raise ValueError(f"{self.name}: плоскость старта у решётки с поворотами рамки SROT пока не поддержана")
        if u:
            d = els[k]
            if d.kind != "drift" or not 0.0 < u < d.L:
                raise ValueError(f"плоскость старта на {u!r} м за входом {d.name} ({d.kind}, L = {d.L!r} м): внутри "
                                 f"элемента — только у дрейфа")
        A = self.addresses()
        P, (a0, u0, v0), th0 = self._walk(upto=k)
        if u:                                              # внутри дрейфа: прямая, рамка та же
            P = P + u * a0
        if u:
            d = els[k]
            d_head, d_tail = dataclasses.replace(d, L=u), dataclasses.replace(d, L=d.L - u)
            new = [d_tail] + els[k + 1:] + els[:k] + [d_head]
            A_new = [A[k]] + A[k + 1:] + A[:k] + [A[k]]
        else:
            new = els[k:] + els[:k]
            A_new = A[k:] + A[:k]
        N = len(new)

        def seq(old):                                      # старые индексы (по ходу пучка) → новые
            out = []
            for i in old:
                if i == k and u:
                    out += [N - 1, 0]                      # кусок до плоскости — в конце, после — в начале
                else:
                    out.append(i - k if i >= k else n - k + i)
            return out

        out = Lattice(self.name, [], energy_mev=self.energy_mev, rf=self.rf, superperiods=self.superperiods,
                      report=self.report, line=self.line, particle=self._particle)
        out.elements = list(new)
        out.aperture_rules = dict(self.aperture_rules)
        out.girders = [(g, seq(ks)) for g, ks in self.girders]
        for c in self.cells():                             # ячейки: имена — прежние (явно)
            s_ = seq(c["members"])
            out._cells.append([c["template"], c["name"], s_[0], s_[-1]])
        out.undulator_types = dict(self.undulator_types)
        out._und_type_of = dict(self._und_type_of)
        out.cavity_types = dict(getattr(self, "cavity_types", {}))
        first = {}
        for kk, e in enumerate(new):
            if e.group and e.group not in first:
                first[e.group] = kk
        unds = sorted((dict(x) for x in getattr(self, "undulators", []) or []), key=lambda x: first.get(x["name"], 0))
        gid_name = {x["id"]: x["name"] for x in getattr(self, "undulators", []) or []}
        for i, x in enumerate(unds, 1):
            x["id"] = f"und_{i:02d}"
        out.undulators = unds
        out.undulator_gaps = {x["name"]: x["gap"] for x in unds}
        s_of, s_ = {}, 0.0
        for e in new:
            if e.kind == "cavity":
                s_of[getattr(e, "_cav_id", None) or e.name] = s_ + e.L / 2.0
            s_ += e.L
        cav = [dict(c, s=s_of.get(c["name"], c.get("s"))) for c in getattr(self, "cavities", []) or []]
        out.cavities = sorted(cav, key=lambda c: c["s"] if c["s"] is not None else 0.0)
        out.device_types = dict(getattr(self, "device_types", {}))
        d_lo, s_ = {}, 0.0                                 # устройства DeviceType: центр — от плоскости старта
        for e in new:
            nm = getattr(e, "_device", None)
            if nm is not None and nm not in d_lo:
                d_lo[nm] = s_
            s_ += e.L
        dv = [dict(d, s=(d_lo[d["name"]] + out.device_types[d["type"]].length / 2.0 if d["name"] in d_lo
                         and d["type"] in out.device_types else d.get("s")))
              for d in getattr(self, "devices", []) or []]
        out.devices = sorted(dv, key=lambda d: d["s"] if d["s"] is not None else 0.0)
        # экраны: источники, зависящие от порядка, — в устойчивую запись
        iid_old = {}
        cnt = 0
        for kk, e in enumerate(els):
            if e.kind not in NOT_MAGNETS:
                cnt += 1
                iid_old[str(cnt)] = kk
        scr = []
        for sc in self.screens:
            src = str(sc.source).strip()
            if sc.mode in ("axis", "global") and src in gid_name:
                sc = dataclasses.replace(sc, source=gid_name[src])
            elif sc.mode == "bend" and src in iid_old:
                kb = iid_old[src]
                e = els[kb]
                if e.kind == "dipole" and e.angle:
                    j = sum(1 for q in range(kb + 1) if els[q].kind == "dipole" and els[q].angle
                            and els[q].name == e.name)
                    sc = dataclasses.replace(sc, source=f"{e.name}[{j}]")
            scr.append(sc)
        out.screens = scr
        out._addr_fixed = A_new
        out._clean_first = (N - 1) if (u and k == 0) else ((n - k) % n if k else 0)
        out._origin = dict(P=np.asarray(P, float), a=np.asarray(a0, float), u=np.asarray(u0, float),
                           v=np.asarray(v0, float), th=(None if th0 is None else float(th0)))
        out._start_lead = float(out.portals()[0])
        return out

    def set_undulator_gaps(self, ring, gaps=None) -> Dict[str, float]:
        """Зазоры ондуляторов этой решётки в кольце ring (собранном из неё): gaps — число (всем), список (по порядку
        вдоль кольца), словарь {имя: зазор}; None — зазоры манифеста (self.undulator_gaps)."""
        names = [u["name"] for u in getattr(self, "undulators", [])]
        if not names:
            raise ValueError("в решётке нет ондуляторов, вставленных with_undulators")
        return set_undulator_gaps(ring, self.undulator_gaps if gaps is None else gaps, names=names)

    def device_bends(self) -> Dict[str, List[int]]:
        """Изгибы экземпляров устройств DeviceType: {экземпляр: [номера элементов ядра j]} (склейка — как machine())."""
        out: Dict[str, List[int]] = {}
        for k, (j, e) in enumerate(zip(self._machine_index(), self.elements)):
            inst = getattr(e, "_device", None)
            if inst is not None and e.kind == "dipole" and j not in out.get(inst, []):
                out.setdefault(inst, []).append(j)
        return out

    def set_device_fields(self, ring, fields=None) -> Dict[str, float]:
        """Множители поля изгибов устройств DeviceType в кольце ring (собранном из этой решётки) — тем же способом,
        что зазор ондулятора (BSCALE): fields — {экземпляр: множитель}; None — начальные из описи (self.devices:
        у экземпляра свой, иначе у типа). Возврат поставленных."""
        want = {d["name"]: float(d.get("field", 1.0)) for d in getattr(self, "devices", []) or []} \
            if fields is None else {str(k): float(v) for k, v in dict(fields).items()}
        bends = self.device_bends()
        cmds = []
        for inst, f in want.items():
            js = bends.get(inst, [])
            if not js:
                if f != 1.0:
                    raise ValueError(f"устройство {inst}: field — множитель поля изгибов, а изгибов у него нет")
                continue
            if fields is None and f == 1.0:
                continue                                   # как собрано — команд нет (прежнее кольцо бит в бит)
            cmds += [("BSCALE", int(j), f) for j in js]
        if cmds:
            ring.push_perturb(cmds)
        return want

    def to_lte(self, path: str, line: str = "RING", header: Sequence[str] = ()) -> str:
        """Решётка → файл .lte elegant (обратное from_lte: Lattice.load(to_lte(lat), energy_mev=…, particle=…) даёт
        ту же решётку, с супериодами). Определения — по одному на различный элемент (одинаковые по параметрам —
        одно имя; разные с одним именем — имя_2, имя_3…), затем супериоды (lt.Cell) — вложенными LINE: вхождения
        шаблона с одинаковым содержимым — одна линия по имени шаблона (в главной — «19*SP»), явное имя named() или
        разошедшиеся после правок вхождения — линия по имени вхождения; затем линия line. Имена — в верхнем
        регистре (elegant регистр не различает). Решётка со сдвинутым стартом (Facility(start=…)) — плоской линией.
        Типы: DRIF, KQUAD, KSEXT, KOCT, MULT, CSBEND (грани, градиенты, фриндж HGAP/FINT1/FINT2), KICKER, MONI, MARK,
        SOLE, ROTATE. Энергия, частица и ВЧ в .lte elegant не входят — они в комментарии шапки, при чтении их задают
        явно; сохранить частицу и энергию в файл — particles.Reference (save/load). Непредставимое в elegant
        (резонаторы, скью-компоненты, k1v, кики на изгибе и прочие виды) — ValueError с именем элемента. Возврат
        пути."""
        r = lambda v: repr(float(v))                         # repr — 17 знаков: чтение вернёт то же число

        def body(e: Element) -> str:
            if e.k1v is not None or e.ksl or e.params or e.kickmap is not None:
                raise ValueError(f"{e.name}: k1v/скью/матрица/кик-карта в .lte elegant не записываются")
            com = []
            if e.tilt:
                com.append(f"TILT={r(e.tilt)}")
            if e.n_slices:
                com.append(f"N_SLICES={int(e.n_slices)}")
            if e.kind == "drift":
                return f"DRIF, L={r(e.L)}"
            if e.kind == "monitor":
                return f"MONI, L={r(e.L)}" if e.L else "MONI"
            if e.kind == "marker":
                return "MARK"
            if e.kind == "srot":
                return f"ROTATE, TILT={r(e.tilt)}"
            if e.kind == "solenoid":
                return ", ".join([f"SOLE, L={r(e.L)}, KS={r(e.sol_ks)}"] + com[1:])
            if e.kind == "kicker":
                return ", ".join([f"KICKER, L={r(e.L)}, HKICK={r(e.hkick)}, VKICK={r(e.vkick)}"] + com)
            if e.kind == "dipole":
                if e.hkick or e.vkick or e.knl:
                    raise ValueError(f"{e.name}: кики/полином на изгибе в CSBEND elegant не записываются")
                p = [f"CSBEND, L={r(e.L)}, ANGLE={r(e.angle)}"]
                p += [f"{k}={r(v)}" for k, v in (("E1", e.e1), ("E2", e.e2), ("K1", e.k1), ("K2", e.k2),
                                                   ("K3", e.k3)) if v]
                if e.lf1 or e.lf2:                           # L_f = 2·HGAP·FINTi (правила elegant, см. _from_lte)
                    h = 0.5 * max(e.lf1, e.lf2)
                    p += [f"HGAP={r(h)}", f"FINT1={r(e.lf1 / (2 * h))}", f"FINT2={r(e.lf2 / (2 * h))}"]
                return ", ".join(p + com)
            if e.kind in ("quad", "sext", "oct", "multipole"):
                comp = {n: v for n, v in ((1, e.k1), (2, e.k2), (3, e.k3)) if v}
                kn = {n: v for n, v in e.knl.items() if v}
                if e.hkick or e.vkick:
                    if len(comp) > 1 or kn or (comp and 1 not in comp):
                        raise ValueError(f"{e.name}: кик в .lte elegant пишется только у квадруполя (KQUAD)")
                    comp.setdefault(1, 0.0)
                if kn and not comp and len(kn) == 1:         # MULT: KNL — интеграл (from_lte делит на L)
                    (n, v), = kn.items()
                    return ", ".join([f"MULT, L={r(e.L)}, ORDER={int(n)}, KNL={r(v * e.L if e.L > 0 else v)}"] + com)
                if kn or len(comp) > 1:
                    raise ValueError(f"{e.name}: несколько компонент поля в одном элементе — в .lte не записать")
                n = next(iter(comp)) if comp else {"quad": 1, "sext": 2, "oct": 3}.get(e.kind)
                if n is None:
                    return f"DRIF, L={r(e.L)}"
                typ = {1: "KQUAD", 2: "KSEXT", 3: "KOCT"}[n]
                p = [f"{typ}, L={r(e.L)}, K{n}={r(comp.get(n, 0.0))}"]
                if e.hkick or e.vkick:
                    p += [f"HKICK={r(e.hkick)}", f"VKICK={r(e.vkick)}"]
                return ", ".join(p + com)
            raise ValueError(f"{e.name}: вид {e.kind!r} в .lte elegant пока не записывается")

        names, defs, seq = {}, [], []                        # имя → [(определение, имя в файле)]
        for e in self.elements:
            d = body(e)
            base = re.sub(r"[^A-Za-z0-9_.$]", "_", e.name).upper() or "E"
            slot = names.setdefault(base, [])
            hit = next((nm for dd, nm in slot if dd == d), None)
            if hit is None:
                hit = base if not slot else f"{base}_{len(slot) + 1}"
                while hit in names and hit != base:
                    hit += "_"
                slot.append((d, hit))
                defs.append(f"{hit}: {d}")
            seq.append(hit)
        def emit(nm: str, toks: List[str]) -> List[str]:   # LINE с переносом строк «&» по ~110 знаков
            res, row = [], f"{nm}: LINE=("
            for k, tk in enumerate(toks):
                tok = tk + (")" if k == len(toks) - 1 else ",")
                if len(row) + len(tok) > 110:
                    res.append(row + "&")
                    row = "    "
                row += tok
            res.append(row if toks else row + ")")
            return res

        main = line.upper()
        cell_lines, top, inst = self._lte_cells(seq, main)  # супериоды → вложенные LINE (нет ячеек — плоско)
        out = []
        for nm, toks in cell_lines:
            out += emit(nm, toks)
        out += emit(main, top)
        sup = collections.Counter(inst)
        sup_txt = (f"{len(inst)} — " + ", ".join(f"{nm} ×{k}" if k > 1 else nm for nm, k in sup.items())
                   if inst else "нет (плоская линия)")
        import datetime
        from . import energy as _en
        try:
            from importlib.metadata import version as _ver
            ver = _ver("synchrotronsim")
        except Exception:
            ver = "(из исходников, без установки)"
        P, pc = self.particle, self.energy_mev
        rf = f"{self.rf[0]} МВ, кратность h = {self.rf[1]}" if self.rf else "нет"
        try:
            kind = "открытая линия" if self.is_line() else "кольцо"
        except Exception:
            kind = "не определено"
        ang = sum(e.angle for e in self.elements if e.kind == "dipole")
        now = datetime.datetime.now().astimezone().strftime("%Y-%m-%d %H:%M:%S %z")
        head = [f"! Решётка «{self.name}» — файл .lte elegant, записан SynchrotronSim {ver} (Lattice.to_lte)",
                f"! дата записи: {now}",
                f"! частица: {P.name}, масса {P.mass_mev:.9g} МэВ, заряд {P.charge:+g} e",
                f"! опорный импульс p0c = {pc:.9g} МэВ/c; полная энергия E = {_en.total_energy(pc, P):.9g} МэВ; "
                f"γ = {_en.gamma(pc, P):.9g}; Bρ = {_en.brho(pc, P):.9g} Тл·м",
                f"! тип: {kind}; длина C = {self.length:.9f} м; сумма углов изгиба {ang:.12f} рад",
                f"! элементов в линии {len(seq)}, различных определений {len(defs)}; ВЧ: {rf}",
                f"! супериоды: {sup_txt}",
                f"! энергия, частица и ВЧ в формат .lte не входят — при чтении задайте их явно:",
                f"!   lt.Lattice(имя, lt.Lattice.read_lte(path), energy_mev={pc:g}, particle=\"{P.name}\""
                + (f", rf={tuple(self.rf)})" if self.rf else ")")]
        head += [h if h.startswith("!") else "! " + h for h in header]
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        with io.open(path, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("\n".join(head + defs + out) + "\n")
        return path

    def _lte_cells(self, seq: List[str], main: str):
        """Супериоды для to_lte: ([(имя линии, имена определений)], токены главной линии, имя линии каждого
        вхождения). Имена линий выбраны так, чтобы from_lte, дав вхождениям имена по правилу lt.Cell (линия
        несколько раз — имя+номер, один раз — имя), получил те же имена, что cells() (в верхнем регистре). Решётка
        без ячеек или со сдвинутым стартом (Facility(start=…): ячейка, разрезанная плоскостью старта) — ([], seq,
        [])."""
        if not self._cells or getattr(self, "_addr_fixed", None) is not None or \
                any(a > b for _, _, a, b in self._cells):
            return [], list(seq), []
        info = self.cells()
        content = [tuple(seq[a:b + 1]) for _, _, a, b in self._cells]
        variants = collections.defaultdict(set)
        for (t, fx, _, _), c in zip(self._cells, content):
            if fx is None:
                variants[t].add(c)
        want = [c["name"].upper() for c in info]

        def read_back(lnames: List[str]) -> List[str]:     # имена вхождений, которые даст from_lte
            cnt, seen, res = collections.Counter(lnames), collections.Counter(), []
            for t in lnames:
                if cnt[t] == 1:
                    res.append(t)
                else:
                    seen[t] += 1
                    res.append(f"{t}{seen[t]:0{max(2, len(str(cnt[t])))}d}")
            return res

        for per_instance in (False, True):                 # сначала по шаблонам (19*SP), иначе — по вхождениям
            lnames = [ci["name"].upper() if (per_instance or fx is not None or len(variants[t]) > 1) else t.upper()
                      for (t, fx, _, _), ci in zip(self._cells, info)]
            body, ok = {}, read_back(lnames) == want
            for nm, c in zip(lnames, content):
                ok = ok and body.setdefault(nm, c) == c
            if ok:
                break
        else:
            raise ValueError(f"{self.name}: имена супериодов не восстановить из .lte — совпадают без учёта регистра?")
        clash = sorted(nm for nm in body if nm in set(seq) or nm == main)
        if clash:
            raise ValueError(f"{self.name}: имя супериода {', '.join(clash)} совпадает с именем элемента или главной "
                             f"линии {main} — в .lte имена общие; переименуйте ячейку")
        start = {a: (nm, b) for (_, _, a, b), nm in zip(self._cells, lnames)}
        top, i = [], 0
        while i < len(seq):
            if i in start:
                nm, b = start[i]
                if top and top[-1][0] == nm:                # подряд одинаковые супериоды — «k*ИМЯ», как в elegant
                    top[-1][1] += 1
                else:
                    top.append([nm, 1])
                i = b + 1
            else:
                top.append([seq[i], 0])                     # элемент вне супериодов
                i += 1
        toks = [t if k <= 1 else f"{k}*{t}" for t, k in top]
        lines_out = []
        for nm in dict.fromkeys(lnames):
            lines_out.append((nm, list(body[nm])))
        return lines_out, toks, lnames


# ---------------------------------------------------------------------------------------------- машина → решётка
_KIND_OF = {"dipole": "dipole", "dq": "dipole", "quad": "quad", "sext": "sext", "oct": "oct",
            "solenoid": "solenoid", "matrix": "matrix", "lens": "lens", "matter": "matter", "esep": "esep", "kickmap": "kickmap",
            "multipole": "multipole", "kicker": "kicker", "corrector": "kicker", "monitor": "monitor",
            "marker": "marker"}


def _bend_angles_from_rows(machine) -> Dict[int, float]:
    """Углы изгибов ПО ГЕОМЕТРИИ строк плоской машины (yaw центров ящиков): yaw_{j+1} − yaw_j = −(α_j + α_{j+1})/2,
    у прямых элементов α = 0 (дрейфы между ними прямые). {j: α} — где угол определён (цепочка изгибов опирается на
    прямой элемент); неплоская машина (наклоны, крен изгиба, проектный крен) — {}. Нужно, чтобы отличить угол от
    статического кика диполя (оба входят в mat_B)."""
    import numpy as np
    E = machine.elements
    n = len(E)
    bend = [str(E.kind[j]) in ("dipole", "dq") and float(E.eff_length[j]) > 0 for j in range(n)]
    tl = getattr(machine, "tilts", None)
    if not any(bend) or (tl is not None and np.any(np.asarray(tl, float) != 0.0)):
        return {}
    if np.any(np.abs(np.asarray(E.pitch, float)) > 1e-12) or np.any(np.abs(np.asarray(E.z, float)) > 1e-9):
        return {}
    if any(bend[j] and abs(float(E.roll[j])) > 1e-12 for j in range(n)):
        return {}
    yaw = np.asarray(E.yaw, float)
    meta = getattr(machine, "meta", None)
    ring = not (meta is not None and meta.is_line)

    def dyaw(a, b):
        d = float(yaw[b] - yaw[a])
        return math.atan2(math.sin(d), math.cos(d))
    al: List[Optional[float]] = [None if bend[j] else 0.0 for j in range(n)]
    for _ in range(2):                                     # вперёд (кольцо — с переходом через конец)
        for j in range(n):
            p = j - 1 if j > 0 else (n - 1 if ring else None)
            if al[j] is None and p is not None and al[p] is not None:
                al[j] = -2.0 * dyaw(p, j) - al[p]
    for j in range(n - 2, -1, -1):                         # назад (линия, начинающаяся изгибами)
        if al[j] is None and al[j + 1] is not None:
            al[j] = -2.0 * dyaw(j, j + 1) - al[j + 1]
    return {j: float(al[j]) for j in range(n) if bend[j] and al[j] is not None}


def from_machine(machine, name: Optional[str] = None, nsl: int = 8) -> "Lattice":
    """Машина (решётка БД, конструктора, документ .ssmachine) → решётка конструктора: элементы с силами MAD-X
    (K = QP·поле, угол изгиба = −QP·mat_B·L, грани −edge, фриндж, крен roll = TILT, мультиполи и скью — knl/ksl),
    дрейфы — по расстояниям ядра (s_in/s_out: ровно та геометрия, что трекается), резонаторы — в своих промежутках
    (доля напряжения × напряжение паспорта), паспорт (энергия, ВЧ, суперпериоды, линия). Обмотки одного магнита —
    один элемент с суммарным полем. Неплоская машина с проектным креном (`Machine.tilts`, конструктор/.lte) —
    крен из него, геометрия 3D восстанавливается обходом. Что не переносится (наклоны pitch вне плоскости без
    проектного крена — ошибки установки, смещения с опорной орбиты) — в report. Обратно: lat.machine() / lat.save(…) /
    lat.write_tables(…)."""
    import numpy as np
    import matrix_tracker as mt
    import ring_cpp
    from .machines import info_of
    QP = float(mt.QP)
    inf = info_of(machine)
    meta = machine.meta
    ring = ring_cpp.CppRing(machine=machine, design_mev=float(inf["energy_mev"]), nsl=nsl, backend="ext",
                            apertures=None)
    try:
        D = ring.describe()
        s_in, s_out, C = np.asarray(ring.s_in, float), np.asarray(ring.s_out, float), float(ring.circumference)
        E = machine.elements
        ptr, mpn, mps = machine.element_multipoles()
        report = collections.Counter()
        out: List[Element] = []
        n = len(E)
        tilts = machine.element_tilts() if getattr(machine, "tilts", None) is not None else None
        pdicts = machine.element_param_dicts() if hasattr(machine, "element_param_dicts") else [{}] * len(E)
        jumps = ring.frame_rolls() if tilts is not None else None   # плоскости поворота: скачок перед элементом j
        geo_ang = _bend_angles_from_rows(machine)          # углы изгибов по геометрии строк (плоская машина)
        gaps = [float(s_in[0])] + [float(s_in[j] - s_out[j - 1]) for j in range(1, n)] + [C - float(s_out[-1])]
        kicked = {}                                        # изгиб с киком в mat_B: рамки ядра — по θ0 (угол + кик),
        for j, a in geo_ang.items():                       # концы дуги — по углу геометрии строк (плоская машина)
            Lj = float(E.eff_length[j])
            if abs(a + QP * float(E.mat_B[j]) * Lj) > 1e-9:
                yw, t2 = float(E.yaw[j]), -a / 2.0
                c = np.array([float(E.x[j]), float(E.y[j]), 0.0])
                O = c + (Lj / -a) * np.array([-math.sin(yw), math.cos(yw), 0.0])
                rz = lambda w, t: np.array([w[0] * math.cos(t) - w[1] * math.sin(t),
                                            w[0] * math.sin(t) + w[1] * math.cos(t), 0.0])
                kicked[j] = (O + rz(c - O, -t2), O + rz(c - O, t2))
        if kicked:                                         # промежутки у таких изгибов — по истинным концам дуги
            p_in = lambda j: kicked[j][0] if j in kicked else np.asarray(D["fr_in"][j][0], float)
            p_out = lambda j: kicked[j][1] if j in kicked else np.asarray(D["fr_out"][j][0], float)
            for g in range(n + 1):
                if g in kicked or (g - 1) in kicked:
                    A = np.asarray(D["plane_fr_out"][0], float) if g == 0 else p_out(g - 1)
                    B = p_in(g) if g < n else np.asarray(D.get("finish_fr_in", D["plane_fr_in"])[0], float)
                    gaps[g] = float(np.linalg.norm(B - A))
        cav_at: Dict[int, list] = {}                      # промежуток g (перед элементом g; n — хвост) → резонаторы
        volt = float(inf["rf"][0])
        for c in machine.cavities:
            P = np.asarray(c.point, float)
            best = None
            for g in range(n + 1):
                A = (np.asarray(D["plane_fr_out"][0], float) if g == 0 else np.asarray(D["fr_out"][g - 1][0], float))
                B = (np.asarray(D["fr_in"][g][0], float) if g < n
                     else np.asarray(D.get("finish_fr_in", D["plane_fr_in"])[0], float))
                d = B - A
                L2 = float(d @ d)
                u = float(np.clip((P - A) @ d / L2, 0.0, 1.0)) if L2 > 0 else 0.0
                dist = float(np.linalg.norm(A + u * d - P))
                if best is None or dist < best[0]:
                    best = (dist, g, u)
            if best[0] > 1e-3:
                report[f"резонатор {c.cavity_id}: не на опорном пути ({best[0]:.3g} м)"] += 1
            cav_at.setdefault(best[1], []).append((best[2], c))
        mp_of = lambda arr, k: ([] if ptr is None else list(arr[ptr[k]:ptr[k + 1]]))
        el_of_j: Dict[int, int] = {}                       # элемент машины j → индекс в out
        km_of = {sp.instance_id: sp for sp in (getattr(machine, "kickmaps", ()) or ())}

        cav_dev = []                                       # резонаторы-устройства: (Cavity машины, тип, длина)
        dr_of_gap: Dict[int, list] = {}                    # дрейфы-ориентиры документа по промежуткам ядра
        for d in getattr(machine, "drifts", ()) or ():
            dr_of_gap.setdefault(int(d.gap), []).append(d)
        drift_cell: Dict[int, str] = {}                    # индекс в out → супериод дрейфа

        def cav_element(u, c, Lc, mt_):
            own = getattr(c, "own", False)
            out.append(Cavity(c.cavity_id, Lc, volt_mv=(float(c.volt_mv) if own and c.volt_mv is not None
                                                        else float(c.volt_share) * volt),
                              phase_deg=c.phase_deg if own else None, harmonic=c.harmonic if own else None,
                              own=own, crab_deg=getattr(c, "crab_deg", None),
                              **(dict(device=mt_.group(1)) if mt_ else {})))
            out[-1]._cav_id = str(c.cavity_id)                # tables() сохранит id (без суффикса _N: RF_1 ≠ RF_1_1)
            if mt_:
                out[-1]._cav_note = str(c.note)
                cav_dev.append((c, mt_.group(1), float(mt_.group(2))))

        def cavs_of(g):
            out_ = []
            for u, c in sorted(cav_at.get(g, []), key=lambda x: x[0]):
                mt_ = re.fullmatch(r"type=([^;]*);L=(\S+)", str(getattr(c, "note", "") or ""))
                out_.append((u, c, float(mt_.group(2)) if mt_ else 0.0, mt_))
            return out_

        def make_plan(recs, cavs, total):
            """План промежутка по дрейфам документа: [(вид, объект, позиция)]; cavs — [(начало, резонатор)].
            Резонатор — там, где его начало совпало со стыком дрейфов (так их ставит вставка устройств). Не сходится
            с геометрией ядра — None (промежуток по зазору, как прежде). total=None — длину не сверять (замыкающий
            промежуток кольца: в зазоре ядра — ещё и невязка замыкания, дрейфы документа точнее)."""
            tot = sum(float(d.length) for d in recs) + sum(x[1][2] for x in cavs)
            tol = 1e-9 * max(1.0, tot)
            if total is not None and abs(tot - total) > tol:
                return None
            plan, pos, q = [], 0.0, 0
            for d in list(recs) + [None]:
                while q < len(cavs) and abs(cavs[q][0] - pos) <= tol:
                    plan.append(("cav", cavs[q][1], pos))
                    pos += cavs[q][1][2]
                    q += 1
                if d is not None:
                    plan.append(("drift", d, pos))
                    pos += float(d.length)
            return plan if q == len(cavs) else None

        plans: Dict[int, list] = {}                        # промежуток → план по дрейфам документа
        if dr_of_gap:
            for g in range(1, n):
                if g in dr_of_gap:
                    p = make_plan(dr_of_gap[g], [(u * gaps[g] - Lc / 2.0, (u, c, Lc, m_))
                                                 for u, c, Lc, m_ in cavs_of(g)], gaps[g])
                    if p is not None:
                        plans[g] = p
            r0, rn = dr_of_gap.get(0, []), dr_of_gap.get(n, [])
            if meta is not None and meta.is_line:          # линия: начало и конец — свои промежутки
                for g, rr in ((0, r0), (n, rn)):
                    p = make_plan(rr, [(u * gaps[g] - Lc / 2.0, (u, c, Lc, m_)) for u, c, Lc, m_ in cavs_of(g)],
                                  gaps[g]) if rr else None
                    if p is not None:
                        plans[g] = p
            elif r0 or rn:                                 # кольцо: плоскость ядра — внутри замыкающего промежутка,
                c0, cn = cavs_of(0), cavs_of(n)            # он один; резонаторы — от граней магнитов (невязка
                span = (sum(float(d.length) for d in list(rn) + list(r0))     # замыкания — у плоскости)
                        + sum(x[2] for x in c0 + cn))
                cv = ([(u * gaps[n] - Lc / 2.0, (u, c, Lc, m_)) for u, c, Lc, m_ in cn]
                      + [(span - (1.0 - u) * gaps[0] - Lc / 2.0, (u, c, Lc, m_)) for u, c, Lc, m_ in c0])
                p = make_plan(list(rn) + list(r0), sorted(cv, key=lambda x: x[0]), None)
                if p is not None:                          # хвост списка (дрейфы rn) — в конец, голова — в начало
                    tot_n = sum(float(d.length) for d in rn)
                    tol = 1e-9 * max(1.0, gaps[n] + gaps[0])
                    is_tail = lambda it: (any(it[1] is d for d in rn) if it[0] == "drift" else it[2] < tot_n - tol)
                    plans[n] = [it for it in p if is_tail(it)]
                    plans[0] = [it for it in p if not is_tail(it)]

        def emit_plan(g, plan):
            for what, x, _ in plan:
                if what == "cav":
                    cav_element(*x)
                else:
                    out.append(Drift(float(x.length), str(x.name)))
                    if x.parent:
                        out[-1].parent = str(x.parent)
                        out[-1]._parent_dev = str(x.parent_dev or x.name)
                    if getattr(x, "device", ""):
                        out[-1]._device = str(x.device)
                    if x.cell:
                        drift_cell[len(out) - 1] = str(x.cell)
            if jumps is not None and g < n and jumps[g]:   # поворот рамки — перед элементом g (как в ядре)
                out.append(Rotate(float(jumps[g]) / TILT_SIGN))

        def gap(g):
            if g in plans:
                emit_plan(g, plans[g])
                return
            if g in dr_of_gap:
                report["дрейфы документа не сходятся с зазором ядра — промежуток по зазору"] += 1
            Lg = gaps[g]
            pos = 0.0
            if jumps is not None and g < n and jumps[g]:
                out.append(Rotate(float(jumps[g]) / TILT_SIGN))
            for u, c in sorted(cav_at.get(g, []), key=lambda x: x[0]):
                # резонатор-устройство (with_devices): тип и длина — в note («type=…;L=…»); длина ставится, если
                # помещается в промежуток (иначе — точкой в центре, как прежде)
                mt_ = re.fullmatch(r"type=([^;]*);L=(\S+)", str(getattr(c, "note", "") or ""))
                Lc = float(mt_.group(2)) if mt_ else 0.0
                if Lc > 0 and not (u * Lg - Lc / 2.0 >= pos - 1e-12 and u * Lg + Lc / 2.0 <= Lg + 1e-12):
                    report[f"резонатор {c.cavity_id}: длина {Lc:g} м не помещается — точкой"] += 1
                    Lc = 0.0
                if u * Lg - Lc / 2.0 - pos > 1e-12:
                    out.append(Drift(u * Lg - Lc / 2.0 - pos))
                own = getattr(c, "own", False)
                out.append(Cavity(c.cavity_id, Lc, volt_mv=(float(c.volt_mv) if own and c.volt_mv is not None
                                                            else float(c.volt_share) * volt),
                                  phase_deg=c.phase_deg if own else None, harmonic=c.harmonic if own else None,
                                  own=own, crab_deg=getattr(c, "crab_deg", None),
                                  **(dict(device=mt_.group(1)) if mt_ else {})))
                out[-1]._cav_id = str(c.cavity_id)            # tables() сохранит id (без суффикса _N: RF_1 ≠ RF_1_1)
                if mt_:
                    out[-1]._cav_note = str(c.note)
                    cav_dev.append((c, mt_.group(1), float(mt_.group(2))))
                pos = u * Lg + Lc / 2.0
            if Lg - pos > 1e-12:
                out.append(Drift(Lg - pos))
            elif Lg - pos < -1e-9:
                report["перекрытие соседних элементов (отрицательный промежуток)"] += 1

        for j in range(n):
            gap(j)
            dev = str(E.device_type[j]) or f"E{j}"
            kind0 = str(E.kind[j])
            kind = _KIND_OF.get(kind0)
            if kind is None:
                kind = "multipole"
                report[f"вид {kind0} → multipole"] += 1
            L = float(E.eff_length[j])
            if tilts is None and (abs(float(E.pitch[j])) > 1e-12 or abs(float(E.z[j])) > 1e-9):
                report["наклон pitch / высота z (вне плоскости)"] += 1
            matB, matG, matGv = float(E.mat_B[j]), float(E.mat_G[j]), float(E.mat_Gv[j])
            mn, ms = mp_of(mpn, j), mp_of(mps, j)
            tilt = float(E.roll[j] if tilts is None else tilts[j]) / TILT_SIGN
            kw = dict(L=L, tilt=tilt, n_slices=int(E.n_slices[j]), device=dev,
                      lf1=float(E.lf1[j]), lf2=float(E.lf2[j]), e1=-float(E.edge1[j]), e2=-float(E.edge2[j]))
            knl, ksl = {}, {}
            for k_, v in enumerate(mn):
                if v:
                    if L > 0 and k_ in (1, 2, 3):
                        knl[k_] = QP * v
                    elif k_ == 0:
                        knl[0] = -QP * v
                    else:
                        knl[k_] = QP * v
            for k_, v in enumerate(ms):
                if v:
                    ksl[k_] = QP * v
            if kind == "dipole":
                kw["angle"] = -QP * matB * L if L > 0 else 0.0
                a_geo = geo_ang.get(j)                     # mat_B = изгиб + статический кик: угол — по геометрии
                if a_geo is not None and abs(a_geo - kw["angle"]) > 1e-9:   # строк, остаток θ0 — кик hkick
                    kw["hkick"] = QP * matB * L + a_geo    # θ0 = −угол + hkick
                    kw["angle"] = a_geo
            elif matB:
                kw["hkick"] = QP * matB * L if L > 0 else QP * matB
            if kind in ("kicker",) and 0 in knl:
                kw["hkick"] = kw.get("hkick", 0.0) - knl.pop(0)
            if kind in ("kicker", "dipole", "quad", "sext", "oct") and 0 in ksl:
                kw["vkick"] = ksl.pop(0) * (L if L > 0 else 1.0)
            if L > 0:
                kw["k1"], kw["k2"], kw["k3"] = QP * matG, QP * float(E.mat_S[j]), QP * float(E.mat_O[j])
                if abs(matGv - matG) > 1e-15 * max(1.0, abs(matG)):
                    kw["k1v"] = QP * matGv
            else:
                for k_, v in ((1, matG), (2, float(E.mat_S[j])), (3, float(E.mat_O[j]))):
                    if v:
                        knl[k_] = knl.get(k_, 0.0) + QP * v
            kw["knl"], kw["ksl"] = knl, ksl
            pd = pdicts[j]
            if "fringe" in pd:
                kw["fringe"] = int(pd["fringe"])
            if kind == "solenoid":
                kw = dict(L=L, device=dev, tilt=kw["tilt"], sol_ks=QP * float(pd.get("Bs", 0.0)),
                          n_slices=kw["n_slices"])
            elif kind == "matrix":
                kw = dict(L=L, device=dev, params={k: v for k, v in pd.items() if _MATRIX_KEY.fullmatch(k)})
            elif kind == "lens":
                kw = dict(L=L, device=dev, tilt=kw["tilt"], params={k: v for k, v in pd.items() if k in _LENS_KEYS},
                          n_slices=kw["n_slices"])
            elif kind == "matter":
                kw = dict(L=L, device=dev, tilt=kw["tilt"], params={k: v for k, v in pd.items() if k in _MATTER_KEYS})
            elif kind == "esep":
                kw = dict(L=L, device=dev, tilt=kw["tilt"], params={k: v for k, v in pd.items() if k in ("es_Ex", "es_Ey")})
            elif kind == "kickmap":
                sp = km_of.get(str(E.instance_id[j]))
                kw = dict(L=L, device=dev, tilt=kw["tilt"])
                if sp is not None:
                    kw.update(kickmap=sp.kickmap(), kick_nslice=int(sp.nslice))
            if kind in ("monitor", "marker"):
                kw = dict(L=L, device=dev, tilt=kw["tilt"])
            if kind != "dipole":
                kw.pop("e1", None); kw.pop("e2", None); kw.pop("lf1", None); kw.pop("lf2", None)
            el_of_j[j] = len(out)
            out.append(Element(dev, kind, **kw))
        gap(n)
        if jumps is not None and jumps[n]:                 # плоскости поворота за последним магнитом
            out.append(Rotate(float(jumps[n]) / TILT_SIGN))
        rf = (float(inf["rf"][0]), int(inf["rf"][1])) if inf["rf"][1] else None
        lat = Lattice(name or (meta.label if meta else f"machine {machine.lattice_id}"), out,
                      energy_mev=float(inf["energy_mev"]), rf=rf, superperiods=int(inf["superperiods"]),
                      report=dict(report), line=bool(meta is not None and meta.is_line),
                      particle=getattr(meta, "particle", None))
        j_of = {}                                          # instance_id (любой обмотки) → элемент машины
        for j in range(n):
            for iid in machine.instances.instance_id[E.members(j)]:
                j_of[str(iid)] = j
        for r in getattr(machine, "apertures", ()) or ():  # камеры: inst: — на сам элемент (id новые), прочие — правила
            if r.match.startswith("inst:"):
                j = j_of.get(r.match[5:])
                if j is not None and j in el_of_j:
                    out[el_of_j[j]].aperture = (r.shape, float(r.ax), float(r.ay), float(r.dx), float(r.dy))
            else:
                lat.set_aperture(r.match, r.shape, r.ax, r.ay, r.dx, r.dy)
        for g in getattr(machine, "groups", ()) or ():     # опоры (girder) — снова опорами
            gk = str(getattr(g, "kind", "") or "undulator")
            ks = sorted({el_of_j[j_of[i]] for i in g.instance_ids if i in j_of and j_of[i] in el_of_j})
            if gk == "girder":
                if ks:
                    lat.add_girder(ks, name=g.group_id)
            elif gk == "undulator" and ks:                 # ондулятор — group у его полюсов (und_NN, как прежде)
                for k in ks:
                    out[k].group = str(g.group_id)
            elif gk.startswith("device:") and ks:          # экземпляр устройства DeviceType: метка и имя элемента
                tn = gk[len("device:"):]
                for k in ks:
                    out[k]._device, out[k]._device_type = str(g.group_id), tn
                    if tn and out[k].dev.startswith(tn + "_"):
                        out[k].name = out[k].dev[len(tn) + 1:]
                for k, e in enumerate(out):                # дрейфы экземпляра — тип из его группы
                    if e.kind == "drift" and getattr(e, "_device", None) == str(g.group_id):
                        e._device_type = tn
            elif gk == "cell" and ks:                      # супериод (lt.Cell): от первого до последнего магнита,
                kd = [k for k, c in drift_cell.items() if c == str(g.group_id)]   # с дрейфами документа — по ним
                lo, hi = min(ks + kd), max(ks + kd)
                lat._cells.append([str(g.group_id), str(g.group_id), lo, hi])
            else:
                lat.report[f"группа {g.group_id} вида {gk} — не переносится"] = 1
        lat._cells.sort(key=lambda c: c[2])
        for t in getattr(machine, "undulator_types", ()) or ():   # типы ондуляторов — по группам und_NN
            lat.undulator_types[t.type_id] = UndulatorType.from_spec(t)
            for gid in t.group_ids:
                lat._und_type_of[str(gid)] = t.type_id
        if cav_dev:                                        # резонаторы-устройства: опись и типы (длина; частота
            s_of, s_ = {}, 0.0                             # типа в машину не пишется — кратность из резонатора)
            for e in out:
                if e.kind == "cavity":
                    s_of[getattr(e, "_cav_id", e.name)] = s_ + e.L / 2.0
                s_ += e.L
            rf_h = float(inf["rf"][1]) if inf["rf"][1] else None
            for c, tn, Lc in cav_dev:
                own = getattr(c, "own", False)
                h = (c.harmonic if own and c.harmonic is not None else rf_h)
                lat.cavity_types.setdefault(tn, CavityType(tn, Lc, harmonic=h))
                lat.cavities.append(dict(name=str(c.cavity_id), type=tn, at=None, offset=None,
                                         volt=(float(c.volt_mv) if own and c.volt_mv is not None
                                               else float(c.volt_share) * volt),
                                         phase=(c.phase_deg if own else None), harmonic=h, own=own,
                                         s=s_of.get(str(c.cavity_id))))
            lat.cavities.sort(key=lambda d: d["s"] if d["s"] is not None else 0.0)
        iid_new, cnt = {}, 0                              # индекс в out → instance_id, который даст tables()
        for k, e in enumerate(out):
            if e.kind not in NOT_MAGNETS:
                cnt += 1
                iid_new[k] = cnt
        for sc in getattr(machine, "screens", ()) or ():   # экраны: ондулятор — по группе, изгиб — по новому id
            src = str(sc.source_ref)
            if sc.mode == "orbit" and src in j_of and j_of[src] in el_of_j:   # магнит — по новому id
                src = str(iid_new[el_of_j[j_of[src]]])
            if sc.mode == "bend":
                j = j_of.get(src)
                if j is None or j not in el_of_j:
                    lat.report[f"экран {sc.screen_id}: нет изгиба {src} — не перенесён"] = 1
                    continue
                src = str(iid_new[el_of_j[j]])
            lat.screen(sc.screen_id, src, float(sc.dist), width_mm=float(sc.width) * 1e3,
                       height_mm=float(sc.height) * 1e3, mode=sc.mode,
                       extract_mrad=float(sc.extract) * 1e3 if sc.mode == "bend" else None,
                       offset_m=float(getattr(sc, "offset", 0.0)) if sc.mode == "orbit" else None,
                       los_h_mrad=float(sc.los_h) * 1e3, los_v_mrad=float(sc.los_v) * 1e3,
                       tilt_h_mrad=float(sc.tilt_h) * 1e3, tilt_v_mrad=float(sc.tilt_v) * 1e3,
                       roll_mrad=float(sc.roll) * 1e3,
                       **(dict(zip(("gx", "gy", "gz"), (float(c) for c in sc.center))) if sc.mode == "global" else {}))
        for what, items in (("датчики BPM (bpm_config)", getattr(machine, "bpms", ())),
                            ("импульсные кикеры (pulsed_kickers)", getattr(machine, "kickers", ()))):
            if items:                                      # в конструкторе их нет — честно в report
                lat.report[f"{what}: {len(items)} шт. не переносятся"] = len(items)
        return lat
    finally:
        ring.close()


# ---------------------------------------------------------------------------------------------- .lte
_KICKIFY = {"SBEN": "dipole", "SBEND": "dipole", "CSBEND": "dipole", "CCBEND": "dipole", "KSBEND": "dipole",
            "BEND": "dipole", "CSRCSBEND": "dipole", "NIBEND": "dipole", "RBEN": "dipole", "RBEND": "dipole",
            "QUAD": "quad", "KQUAD": "quad", "QUADRUPOLE": "quad", "KQUSE": "quad",
            "SEXT": "sext", "KSEXT": "sext", "SEXTUPOLE": "sext",
            "OCTU": "oct", "OCT": "oct", "KOCT": "oct", "OCTUPOLE": "oct",
            "MULT": "multipole", "MULTIPOLE": "multipole",
            "HKICK": "kicker", "VKICK": "kicker", "KICKER": "kicker", "EHKICK": "kicker", "EVKICK": "kicker",
            "EKICKER": "kicker", "HKICKER": "kicker", "VKICKER": "kicker",
            "MONI": "monitor", "HMON": "monitor", "VMON": "monitor", "MONITOR": "monitor",
            "MARK": "marker", "MARKER": "marker", "WATCH": "marker",
            "ECOL": "collimator", "RCOL": "collimator", "SCRAPER": "collimator", "MAXAMP": "maxamp",
            "RFCA": "cavity", "RFCW": "cavity", "RFCAVITY": "cavity", "ROTATE": "srot", "SROT": "srot",
            "RFDF": "cavity", "CRABCAVITY": "cavity",
            "SOLE": "solenoid", "SOLENOID": "solenoid", "EMATRIX": "matrix", "BEAMBEAM": "lens",
            "MATTER": "matter", "SCATTER": "matter",
            "DRIF": "drift", "DRIFT": "drift", "EDRIFT": "drift", "CSRDRIFT": "drift", "LSCDRIFT": "drift"}
# переносятся (прочие ненулевые — в report): силы, углы, грани, фриндж, наклон, кики, срезы, ВЧ
_USED = {"L", "ANGLE", "K1", "K2", "K3", "J1", "J2", "J3", "E1", "E2", "TILT", "HGAP", "FINT", "FINT1", "FINT2",
         "EDGE1_EFFECTS", "EDGE2_EFFECTS", "HKICK", "VKICK", "KICK", "N_SLICES", "N_KICKS", "KNL", "ORDER", "VOLT",
         "FREQ", "PHASE", "KS", "VOLTAGE", "FREQUENCY", "CHARGE", "XSIZE", "YSIZE", "XCENTER", "YCENTER"}
_USED_BY_TYPE = {"MATTER": {"XO", "ENERGY_DECAY", "LEFFECTIVE"}, "SCATTER": {"X", "XP", "Y", "YP", "DP"},
                 "ECOL": {"X_MAX", "Y_MAX", "DX", "DY"}, "RCOL": {"X_MAX", "Y_MAX", "DX", "DY"},
                 "SCRAPER": {"POSITION", "DIRECTION"}, "MAXAMP": {"X_MAX", "Y_MAX", "ELLIPTICAL"}}
_HARMLESS = {"INTEGRATION_ORDER", "SYNCH_RAD", "ISR", "ISR1PART", "USE_RAD_DIST", "ADD_OPENING_ANGLE", "SQRT_ORDER",
             "NONLINEAR", "EXPANSION_ORDER", "GROUP", "EDGE_ORDER", "BORE", "CHANGE_P0", "N_BINS"}


def _parse_lte(path: str):
    """Определения и линии .lte: ({имя: {"type", параметры…, "_str": [строковые ключи]}}, {линия: [токены]},
    порядок линий). `&` переносит следующую строку, комментарии «!», имена — в верхнем регистре."""
    with io.open(path, encoding="utf-8", errors="replace") as fh:
        txt = fh.read()
    txt = re.sub(r"!.*$", "", txt, flags=re.M)
    txt = re.sub(r"&[ \t]*\r?\n", " ", txt)
    elems, lines, order = {}, {}, []
    for m in re.finditer(r"^\s*\"?([A-Za-z0-9_.$\-]+)\"?\s*:\s*(.*)$", txt, re.M):
        name, body = m.group(1).upper(), m.group(2).strip()
        if re.match(r"(?i)line\s*=", body):
            lines[name] = [t.strip() for t in body[body.index("(") + 1:body.rindex(")")].split(",") if t.strip()]
            order.append(name)
            continue
        t = re.match(r"([A-Za-z_]+)", body)
        if not t:
            continue
        d = {"type": t.group(1).upper()}
        for kv in re.finditer(r"([A-Za-z0-9_]+)\s*=\s*([-+]?[\d.]+(?:[eE][-+]?\d+)?)", body):   # и «+1.5»
            d[kv.group(1).upper()] = float(kv.group(2))
        strs = {k.upper(): v for k, v in re.findall(r'([A-Za-z0-9_]+)\s*=\s*"([^"]*)"', body)}
        if strs:
            d["_str"] = strs
        elems[name] = d
    return elems, lines, order


def expand_line(name: str, lines: Dict[str, list], depth: int = 0, signed: bool = False) -> List[str]:
    """Развёртка линии: вложенные LINE, `n*ИМЯ`, `-ИМЯ` (обратный порядок). signed — элементы, пройденные в
    обратную сторону (нечётное число «-» над ними), с префиксом «-»: у них elegant меняет местами грани (E1↔E2…)."""
    if depth > 50:
        raise RuntimeError(f"линия {name}: вложенность глубже 50 — похоже на цикл")
    out = []
    for tok in lines[name]:
        t, rev = tok.strip(), False
        if t.startswith("-"):
            t, rev = t[1:].strip(), True
        n = 1
        m = re.match(r"(\d+)\s*\*\s*(.+)", t)
        if m:
            n, t = int(m.group(1)), m.group(2).strip()
        t = t.strip("()").strip('"').upper()
        piece = expand_line(t, lines, depth + 1, signed) if t in lines else [t]
        if rev:
            piece = piece[::-1]
            if signed:
                piece = [s[1:] if s.startswith("-") else "-" + s for s in piece]
        out += piece * n
    return out


def _lte_top_cells(name: str, lines: Dict[str, list]) -> List[Tuple[Optional[str], List[str]]]:
    """Верхний уровень линии name для супериодов: [(имя вложенной линии | None, развёрнутые токены со знаком, как
    expand_line(signed=True))]. Вхождение вложенной линии (n*ИМЯ — n вхождений, -ИМЯ — обращённое) — супериод с
    шаблоном по имени линии; элемент — вне супериодов. Линия из одной вложенной без множителя (обёртка) — спуск в
    неё."""
    nm = name
    for _ in range(50):
        toks = lines[nm]
        t = toks[0].strip().strip('"').upper() if len(toks) == 1 else ""
        if t in lines and t != nm:
            nm = t
            continue
        break
    out = []
    for tok in lines[nm]:
        t, rev = tok.strip(), False
        if t.startswith("-"):
            t, rev = t[1:].strip(), True
        k = 1
        m = re.match(r"(\d+)\s*\*\s*(.+)", t)
        if m:
            k, t = int(m.group(1)), m.group(2).strip()
        t = t.strip("()").strip('"').upper()
        sub = t in lines
        piece = expand_line(t, lines, depth=1, signed=True) if sub else [t]
        if rev:
            piece = [s[1:] if s.startswith("-") else "-" + s for s in piece[::-1]]
        for _ in range(k):
            out.append((t if sub else None, list(piece)))
    return out


def element_from_lte(name: str, p: dict, report: collections.Counter, keep_markers: bool = False,
                     energy_mev: Optional[float] = None):
    """Элемент .lte (параметры p — ключи в верхнем регистре) → Element или None (выброшен). Непереносимое —
    в report («ТИП» — выброшенный тип; «ТИП.ПАРАМЕТР» — неперенесённый ненулевой параметр). energy_mev — опорная
    энергия (нужна BEAMBEAM: сила ∝ 1/γ)."""
    import matrix_tracker as mt
    typ = p["type"]
    kind = _KICKIFY.get(typ)
    if kind is None:
        report[typ] += 1
        L = float(p.get("L", 0.0))
        return Element(name, "drift", L) if L else None
    for k, v in p.items():
        if kind == "matrix" and _MATRIX_KEY.fullmatch(k):
            continue
        own = _USED_BY_TYPE.get(typ, ())
        if k not in _USED and k not in own and k not in _HARMLESS and k not in ("type", "_str") and v:
            report[f"{typ}.{k}"] += 1
    for k in (p.get("_str") or {}):
        if not (typ == "SCRAPER" and k == "INSERT_FROM"):   # INSERT_FROM скрепера переносится (ниже)
            report[f"{typ}.{k} (файл)"] += 1
    L = float(p.get("L", 0.0))
    nsl = int(p.get("N_SLICES", p.get("N_KICKS", 0)) or 0)
    tilt = float(p.get("TILT", 0.0))
    if kind == "srot":                                  # ROTATE (elegant) TILT=… / SROT (MAD) ANGLE=…
        return Element(name, "srot", 0.0, tilt=float(p.get("TILT", p.get("ANGLE", 0.0))))
    if kind == "drift":
        return Element(name, "drift", L)
    if kind == "solenoid":
        if not L > 0:
            report["SOLE нулевой длины"] += 1
            return None
        return Element(name, "solenoid", L, sol_ks=float(p.get("KS", 0.0)), n_slices=nsl)
    if kind == "matrix":
        return Element(name, "matrix", L, params=_ematrix_params(p, report))
    if kind == "maxamp":                                  # MAXAMP: камера всем следующим (from_lte держит состояние)
        return None
    if kind == "collimator":                              # ECOL/RCOL: полуоси (0 — без ограничения), DX/DY; SCRAPER
        if typ == "SCRAPER":
            d = int(float(p.get("DIRECTION", 0) or 0))
            ins = (p.get("_str") or {}).get("INSERT_FROM", "").strip().lower()
            if ins:                                       # elegant: INSERT_FROM (+x, -x, +y, -y) главнее DIRECTION
                if ins not in ("+x", "x", "+y", "y", "-x", "-y"):
                    raise ValueError(f"{name}: SCRAPER INSERT_FROM {ins!r} (+x, -x, +y, -y)")
                d = {"+x": 0, "x": 0, "+y": 1, "y": 1, "-x": 2, "-y": 3}[ins]
            if d not in (0, 1, 2, 3):
                raise ValueError(f"{name}: SCRAPER DIRECTION {d} (0 +x, 1 +y, 2 −x, 3 −y)")
            return Scraper(name, float(p.get("POSITION", 0.0) or 0.0), ("+x", "+y", "-x", "-y")[d], L=L)
        inf = float("inf")
        ax, ay = (float(p.get(k, 0.0) or 0.0) or inf for k in ("X_MAX", "Y_MAX"))
        if ax == inf and ay == inf:
            return Element(name, "drift", L) if L else None
        return Collimator(name, L, "ellipse" if typ == "ECOL" else "rect", ax, ay, float(p.get("DX", 0.0) or 0.0),
                          float(p.get("DY", 0.0) or 0.0))
    if kind == "matter" and typ == "MATTER":              # вещество: XO, ENERGY_DECAY (по умолчанию 0), LEFFECTIVE
        x0 = float(p.get("XO", 0.0))
        if not x0:
            return Element(name, "drift", L) if L else None
        le = float(p.get("LEFFECTIVE", 0.0) or 0.0)
        return Matter(name, L, x0, thickness=le if le > 0 else None, decay=bool(float(p.get("ENERGY_DECAY", 0) or 0)))
    if kind == "matter":                                  # SCATTER: СКО X, XP, Y, YP, DP
        return Scatter(name, *(float(p.get(k, 0.0) or 0.0) for k in ("X", "XP", "Y", "YP", "DP")), L=L)
    if kind == "lens":                                    # BEAMBEAM elegant: жёсткий гауссов встречный сгусток
        q = float(p.get("CHARGE", 0.0))                   # Кл; знак — заряд встречного (> 0 притягивает электроны)
        if energy_mev is None:
            raise ValueError(f"{name}: BEAMBEAM — нужна энергия решётки (сила зависит от энергии пучка)")
        return BeamBeam(name, abs(q) / 1.602176634e-19, float(p.get("XSIZE", 0.0)), float(p.get("YSIZE", 0.0)),
                        energy_mev=energy_mev, x0=float(p.get("XCENTER", 0.0)), y0=float(p.get("YCENTER", 0.0)),
                        opposing_charge=1.0 if q >= 0 else -1.0, L=L)
    if kind == "marker":
        return Element(name, "marker", 0.0) if keep_markers else (Element(name, "drift", L) if L else None)
    if kind == "monitor":
        return Element(name, "monitor", L)
    if kind == "cavity" and typ in ("RFDF", "CRABCAVITY"):   # ВЧ-дефлектор: краб в плоскости TILT (рад elegant)
        # elegant RFDF: Δx' ∝ cos(φ + ω·Δt) (сверено трекингом), у нас sin(φ + k·τ) ⇒ φ_наша = PHASE + 90°
        e = Element(name, "cavity", L, volt_mv=float(p.get("VOLTAGE", p.get("VOLT", 0.0))) * 1e-6, cav_own=True,
                    crab_deg=math.degrees(tilt), phase_deg=float(p.get("PHASE", 0.0)) + 90.0)
        e._lte_crab_freq = float(p.get("FREQUENCY", p.get("FREQ", 0.0)) or 0.0)
        return e
    if kind == "cavity":
        e = Element(name, "cavity", L, volt_mv=float(p.get("VOLT", 0.0)) * 1e-6)
        e._lte_freq, e._lte_phase = float(p.get("FREQ", 0.0) or 0.0), float(p.get("PHASE", 0.0) or 0.0)
        return e
    jn = {n: float(p[f"J{n}"]) for n in (1, 2, 3) if p.get(f"J{n}")}
    if kind == "kicker":
        h = float(p.get("HKICK", p.get("KICK", 0.0) if typ in ("HKICK", "EHKICK", "HKICKER") else 0.0))
        v = float(p.get("VKICK", p.get("KICK", 0.0) if typ in ("VKICK", "EVKICK", "VKICKER") else 0.0))
        return Element(name, "kicker", L, hkick=h, vkick=v, tilt=tilt, n_slices=nsl)
    if kind == "multipole":                              # elegant MULT: KNL порядка ORDER (интеграл) ± L
        n = int(p.get("ORDER", 1)); knl = float(p.get("KNL", 0.0))
        val = knl / L if L > 0 else knl
        return Element(name, "multipole", L, knl={n: val} if val else {}, tilt=tilt, n_slices=nsl)
    k1, k2, k3 = (float(p.get(k, 0.0)) for k in ("K1", "K2", "K3"))
    hk, vk = float(p.get("HKICK", 0.0)), float(p.get("VKICK", 0.0))
    if kind == "dipole":
        ang = float(p.get("ANGLE", 0.0))
        e1, e2 = float(p.get("E1", 0.0)), float(p.get("E2", 0.0))
        if typ in ("RBEN", "RBEND"):                      # прямоугольный: грани + ANGLE/2 (как elegant RBEN)
            e1 += ang / 2.0; e2 += ang / 2.0
            if ang:                                       # L у RBEN — хорда; дуга = L·(θ/2)/sin(θ/2) (сверено с elegant)
                L = L * (ang / 2.0) / math.sin(ang / 2.0)
            report["RBEN→сектор с гранями ANGLE/2"] += 1
        lf1, lf2 = mt.lte_fringe_lengths(p)
        if float(p.get("EDGE1_EFFECTS", 1.0)) == 0.0:
            e1 = 0.0
        if float(p.get("EDGE2_EFFECTS", 1.0)) == 0.0:
            e2 = 0.0
        if not ang:
            return Element(name, "multipole" if (k1 or k2 or k3 or jn) else "drift", L, k1=k1, k2=k2, k3=k3,
                           ksl=jn, tilt=tilt, n_slices=nsl) if (k1 or k2 or k3 or jn or L) else None
        return Element(name, "dipole", L, angle=ang, e1=e1, e2=e2, k1=k1, k2=k2, k3=k3, lf1=lf1, lf2=lf2, ksl=jn,
                       tilt=tilt, n_slices=nsl, hkick=hk, vkick=vk)
    # края KQUAD elegant (EDGE1/2_EFFECTS) — мягкие, по интегралам краевого поля (I0P, I1P, …; без них эффект 0 —
    # сверено): это другая модель, чем жёсткий край Ли-Уайтинга (fringe=True, ≡ pyAT FringeQuadEntrance), и она не
    # переносится; интегралы, если заданы, попадают в report как непереносимые параметры
    return Element(name, kind, L, k1=k1, k2=k2, k3=k3, ksl=jn, tilt=tilt, n_slices=nsl, hkick=hk, vkick=vk)


def _ematrix_params(p: dict, report) -> Dict[str, float]:
    """EMATRIX elegant → параметры матричного элемента SynchrotronSim. У elegant незаданные Rij — НУЛИ (сверено;
    диагональ задают явно). Линейная часть (C, R) — как есть (наклоны и канонические импульсы совпадают в первом
    порядке; 5-я — путь у обоих). Второй порядок переводится из наклонов x′, y′ в импульсы px = x′(1+δ) (при C = 0 —
    точно во втором порядке; при C ≠ 0 — приближение, в report). Столбец продольной координаты ядро не поддерживает:
    он ставится единичным (в report, если у elegant иначе — в т. ч. незаданный R55)."""
    import numpy as np
    C = np.zeros(6); R = np.zeros((6, 6)); T = np.zeros((6, 6, 6)); hasT = False
    for k, v in p.items():
        if not _MATRIX_KEY.fullmatch(k) or not v:
            continue
        if k[0] == "C":
            C[int(k[1]) - 1] = v
        elif k[0] == "R":
            R[int(k[1]) - 1, int(k[2]) - 1] = v
        else:
            T[int(k[1]) - 1, int(k[2]) - 1, int(k[3]) - 1] = v; hasT = True
    # наклоны → канонические импульсы во втором порядке (уже линейная R даёт члены x·δ: px = x′(1+δ))
    Tn = T.copy()
    for i in range(6):                                         # вход: x′ = px − px·δ
        for j in (1, 3):
            Tn[i, j, 5] -= R[i, j]
    for i in (1, 3):                                           # выход: px = x′·(1 + δ_вых), δ_вых = R6·z
        for j in range(6):
            for q in range(6):
                Tn[i, j, q] += R[i, j] * R[5, q]
    if np.any(C) and np.any(Tn != T):
        report["EMATRIX: при C ≠ 0 перевод наклонов во втором порядке приближённый"] += 1
    T = Tn
    if np.any(R[:, 4] != np.eye(6)[:, 4]):
        report["EMATRIX: зависимость от продольной координаты (Ri5) — не перенесена"] += 1
        R[:, 4] = np.eye(6)[:, 4]
    out = {}
    for i in range(6):
        if C[i]:
            out[f"C{i + 1}"] = float(C[i])
        for j in range(6):
            if R[i, j] != (1.0 if i == j else 0.0):
                out[f"R{i + 1}{j + 1}"] = float(R[i, j])
            for q in range(6):
                if T[i, j, q] and j != 4 and q != 4:
                    out[f"T{i + 1}{j + 1}{q + 1}"] = float(T[i, j, q])
    return out


def _from_lte(path: str, line: Optional[str] = None, energy_mev: float = 6000.0,
             rf: Optional[Tuple[float, int]] = None, superperiods: int = 1, keep_markers: bool = False,
             name: Optional[str] = None, particle=None) -> Lattice:
    """Решётка из .lte: линия line (по умолчанию RING/R/LATTICE/MACHINE/ALL или последняя объявленная),
    элементы — по типам elegant (матричные SBEN/QUAD/… — как киковые: тело ядра всегда симплектическое).
    rf — (МВ, кратность); не задано, а в линии есть RFCA, — напряжение Σ VOLT, кратность — FREQ·C/c.
    particle — частица пучка (synchrotronsim.particles; None — электрон, как &change_particle elegant): у
    не-электрона кратности резонаторов по FREQ — f·C/(β0·c) (период обращения C/(β0·c), β0 при energy_mev = p0c)."""
    elems, lines, order = _parse_lte(path)
    if line is None:
        for cand in ("RING", "R", "LATTICE", "MACHINE", "ALL"):
            if cand in lines:
                line = cand
                break
        else:
            line = order[-1] if order else None
    if line is None or line.upper() not in lines:
        raise ValueError(f"линия {line!r} не найдена; есть: {', '.join(sorted(lines)) or '—'}")
    signed = expand_line(line.upper(), lines, signed=True)
    seq = [t[1:] if t.startswith("-") else t for t in signed]
    tops = _lte_top_cells(line.upper(), lines)            # супериоды: вложенные линии верхнего уровня
    if [s for _, piece in tops for s in piece] != signed:  # необычный синтаксис — без супериодов, как прежде
        tops = [(None, signed)]
    grp = [g for g, (_, piece) in enumerate(tops) for _ in piece]
    owner = []                                            # супериод (номер в tops) каждого элемента решётки
    report = collections.Counter()
    out = []
    amp = None                                            # MAXAMP: камера всем следующим элементам-строкам
    for t, ts, g in zip(seq, signed, grp):
        p = elems.get(t)
        if p is None:
            raise ValueError(f"элемент {t} встречается в линии, но не объявлен")
        if p["type"] == "MAXAMP":
            ax, ay = (float(p.get(k, 0.0) or 0.0) or float("inf") for k in ("X_MAX", "Y_MAX"))
            ell = int(float(p.get("ELLIPTICAL", 0) or 0))   # elegant: по умолчанию прямоугольник (сверено)
            amp = None if (ax == ay == float("inf")) else ("ellipse" if ell else "rect", ax, ay, 0.0, 0.0)
            for k, v in p.items():
                if k not in ("type", "_str", "X_MAX", "Y_MAX", "ELLIPTICAL") and v:
                    report[f"MAXAMP.{k}"] += 1
            continue
        e = element_from_lte(t, p, report, keep_markers, energy_mev=energy_mev)
        if e is not None and ts.startswith("-") and e.kind == "dipole":   # обращённый (-ИМЯ, -ЛИНИЯ): грани
            e.e1, e.e2, e.lf1, e.lf2 = e.e2, e.e1, e.lf2, e.lf1               # меняются местами, как у elegant
        if e is not None:
            if amp is not None and e.aperture is None and e.kind not in NOT_MAGNETS:
                e.aperture = amp
            out.append(e)
            owner.append(g)
    lat = Lattice(name or f"{os.path.basename(path)}:{line}", out, energy_mev=energy_mev, rf=rf,
                  superperiods=superperiods, report=dict(report), particle=particle)
    span = {}
    for i, g in enumerate(owner):
        if tops[g][0] is not None:
            span.setdefault(g, [i, i])[1] = i
    lat._cells = [[tops[g][0], None, a, b] for g, (a, b) in sorted(span.items())]
    try:
        lat.cells()
    except ValueError:                                    # имена вхождений совпали (линия SP ×38 и линия SP05) —
        lat._cells = []                                   # без супериодов, адреса ИМЯ[k]
    c_light = 299792458.0
    # путь света за оборот опорной частицы c·T0: у электрона — периметр (соглашение β = 1, прежняя арифметика),
    # у прочих частиц — C/β0 (частота ВЧ f = h·β0c/C, как ядро и elegant)
    rev = lat.length
    from .particles import get as _get_particle
    P = _get_particle(lat.particle)
    if not P.is_electron:                                  # e± — прежняя арифметика (как ядро: electron())
        rev = lat.length / (float(energy_mev) / math.sqrt(float(energy_mev) ** 2 + P.mass_mev ** 2))
    # ускоряющие резонаторы (RFCA…; ВЧ-дефлекторы RFDF/CRABCAVITY — не основная ВЧ)
    cav = [elems[t] for t in seq if _KICKIFY.get(elems[t]["type"]) == "cavity"
           and elems[t]["type"] not in ("RFDF", "CRABCAVITY")]
    freq = float(cav[0].get("FREQ", 0.0) or 0.0) if cav else 0.0   # основная частота — первого RFCA
    if rf is None and cav:
        main = [c for c in cav if float(c.get("FREQ", 0.0) or 0.0) == freq]
        volt = sum(float(c.get("VOLT", 0.0)) for c in main) * 1e-6
        harm = int(round(freq * rev / c_light)) if freq else 0
        lat.rf = (volt, harm)
    for e in lat.elements:                                  # краб: кратность ТОЧНО FREQUENCY·C/c (не округляем:
        f_c = getattr(e, "_lte_crab_freq", None)            # наклон удара ∝ k = 2πf/c, а линия бывает короткой)
        if f_c:
            e.harmonic = f_c * rev / c_light
    f_main = None if rf is not None else freq               # rf задан — основная ВЧ на кратности h паспорта
    for e in lat.elements:                                  # резонатор на ИНОЙ частоте (гармонический) — свои
        f_e = getattr(e, "_lte_freq", None)                 # параметры: кратность FREQ·C/c, фаза PHASE, VOLT
        if e.kind != "cavity" or not f_e:
            continue
        h_e = round(f_e * rev / c_light)
        other = (f_e != f_main) if rf is None else (bool(rf[1]) and h_e != int(rf[1]))
        if other:
            e.cav_own = True
            e.harmonic = float(h_e)
            e.phase_deg = float(getattr(e, "_lte_phase", 0.0))
            lat.report["RFCA на своей частоте → резонатор со своими параметрами"] = \
                lat.report.get("RFCA на своей частоте → резонатор со своими параметрами", 0) + 1
    return lat


# Установка из независимых объектов (решётка + ондуляторы + резонаторы + экраны + неточности) — synchrotronsim.facility;
# реэкспорт, чтобы всё конструирование было под lt.*: lt.Facility, lt.UndulatorGroup/UndulatorSet,
# lt.CavityGroup/CavitySet, lt.ScreenSet,
# lt.Errors, lt.Model (модель расчёта)
from .facility import (CavityGroup, CavitySet, DeviceGroup, DeviceSet, Errors, Facility, Model,  # noqa: E402,F401
                       ScreenSet, StartPlane, UndulatorGroup, UndulatorSet,
                       bpm_reading)
from .facility_viz import FacilityScene  # noqa: E402,F401
from .supply import SupplyModel, SupplyResponse  # noqa: E402,F401
from .beam import Beam  # noqa: E402,F401
# доска, симулятор, чёрный ящик, актёры (docs/SIMULATOR_ARCHITECTURE.md, этап В)
from .board import Board  # noqa: E402,F401
from .simulator import BeamState, ProgramActor, Simulator  # noqa: E402,F401
from .blackbox import Recorder  # noqa: E402,F401
from .snapshot import Snapshot  # noqa: E402,F401
