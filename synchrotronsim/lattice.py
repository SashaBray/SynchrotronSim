# -*- coding: utf-8 -*-
"""Конструктор решётки: загрузить из `.lte` (elegant) или набрать из элементов — и получить `Machine`.

    from synchrotronsim import lattice as lt
    lat = lt.from_lte("workspace/lte/configuration_v3_syberia/s2lattice.lte", energy_mev=3000, rf=(2.5, 75))
    lat.closure()                       # невязка замыкания: зазор, угол; lat.report — что не перенесено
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

ГЕОМЕТРИЯ — обход линии от (0, 0) по оси X опорной орбитой (`step`, та же формула, что `lte_to_lattice.step`):
центр «ящика» прямого элемента — середина, у изгиба — середина дуги, yaw — касательная там. Дрейфы в Machine не
входят (промежутки между гранями ядро считает само). Изгибы с TILT ≠ 0 (вертикальные) пока не поддержаны.

СБОРКА — `Lattice.tables()` строит таблицы БД (lattice_configs, element_connectivity, hardware_library,
element_transforms, rf_cavities, multipoles) и разбирает их `MemoryRepository` — Machine та же, что дала бы БД с
этими строками; `write_tables(папка)` пишет их CSV-файлами (рабочая папка для `CppRing(ws=…)` и сервера).
"""
from __future__ import annotations

import collections
import dataclasses
import hashlib
import io
import math
import os
import re
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

KINDS = ("dipole", "quad", "sext", "oct", "multipole", "kicker", "monitor", "marker", "cavity", "drift")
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
    device: str = ""

    def __post_init__(self):
        if self.kind not in KINDS:
            raise ValueError(f"{self.name}: вид {self.kind!r} (допустимы {', '.join(KINDS)})")
        if self.L < 0:
            raise ValueError(f"{self.name}: длина {self.L} < 0")
        self.knl = {int(n): float(v) for n, v in self.knl.items()}
        self.ksl = {int(n): float(v) for n, v in self.ksl.items()}
        if any(n < 0 for n in list(self.knl) + list(self.ksl)):
            raise ValueError(f"{self.name}: порядок мультиполя < 0")

    @property
    def dev(self) -> str:
        return self.device or self.name


# ---------------------------------------------------------------------------------------------- фабрики
def Drift(L: float, name: str = "D") -> Element:
    return Element(name, "drift", L)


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


def Cavity(name, L=0.0, volt_mv=0.0, **kw) -> Element:
    return Element(name, "cavity", L, volt_mv=volt_mv, **kw)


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
                 rf: Optional[Tuple[float, int]] = None, superperiods: int = 1, report: Optional[dict] = None):
        self.name = str(name)
        self.elements: List[Element] = []
        self.energy_mev = float(energy_mev)
        self.rf = rf
        self.superperiods = int(superperiods)
        self.report = dict(report or {})
        self.extend(elements)

    def add(self, *elements: Element) -> "Lattice":
        for e in elements:
            if not isinstance(e, Element):
                raise TypeError(f"элемент решётки — Element, не {type(e).__name__}")
            self.elements.append(e)
        return self

    def extend(self, elements: Iterable[Element]) -> "Lattice":
        return self.add(*list(elements))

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
    def survey(self):
        """[(элемент, s_вход, центр x, центр y, yaw центра)] по опорной орбите от (0, 0) вдоль X."""
        x = y = th = s = 0.0
        out = []
        for e in self.elements:
            if e.angle and e.tilt:
                raise NotImplementedError(f"{e.name}: изгиб с TILT (вертикальный/наклонный) пока не поддержан")
            xc, yc, yaw, x, y, th = step(x, y, th, e.L, e.angle)
            out.append((e, s, xc, yc, yaw))
            s += e.L
        return out

    def closure(self) -> dict:
        """Замкнутость кольца: зазор конца и начала (м), Σ угла (рад, доля 2π), невязка угла (рад), closed —
        зазор < 1 мкм и невязка угла < 1 мкрад (кольцо), иначе линия (портал)."""
        x = y = th = 0.0
        for e in self.elements:
            _, _, _, x, y, th = step(x, y, th, e.L, e.angle)
        tot = sum(e.angle for e in self.elements)
        turns = round(tot / (2 * math.pi))
        dth = tot - 2 * math.pi * turns
        gap = math.hypot(x, y)
        return dict(gap_m=gap, angle_sum=tot, turns=turns, angle_err=dth, length=self.length,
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
        lc, cn, mp, cav, devs = [], [], [], [], {}
        iid = 0
        for e, s0, xc, yc, yaw in self.survey():
            if e.kind == "drift":
                continue
            if e.kind == "cavity":
                cav.append([f"{e.name}_{len(cav) + 1}", lid, f(xc), f(yc), "0.0", f(math.cos(yaw)),
                            f(math.sin(yaw)), "0.0", "", e.name])
                cav[-1].append(e.volt_mv)              # временно: доля считается ниже
                continue
            iid += 1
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
            lc.append([lid, str(iid), e.dev, f(xc), f(yc), "0.0", f(yaw), "0.0", f(TILT_SIGN * e.tilt), "-", "1.0",
                       f(matB), f(matG), f(matS), f(matO), matGv, f(L), kind, str(int(e.n_slices or 0)),
                       f(-e.e1), f(-e.e2), f(e.lf1), f(e.lf2)])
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
        vsum = sum(r[-1] for r in cav)
        for r in cav:
            v = r.pop()
            r[8] = f(v / vsum) if vsum > 0 else f(1.0 / len(cav))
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
                                             "note"], "rows": cav}
        if mp:
            out["multipoles"] = {"header": ["lattice_id", "instance_id", "order", "normal", "skew"], "rows": mp}
        return out

    def passport(self) -> dict:
        volt, harm = self.rf if self.rf else (0.0, 0)
        return dict(label=self.name, energy_mev=self.energy_mev, rf=(float(volt), int(harm)),
                    superperiods=self.superperiods)

    def machine(self, lattice_id: int = 900):
        """Machine этой решётки — разбор таблиц `tables()` тем же кодом, что у БД (MemoryRepository)."""
        from .db import MemoryRepository
        tabs = self.tables(lattice_id)
        h = hashlib.sha256(repr(sorted((k, v["header"], v["rows"]) for k, v in tabs.items())).encode()).hexdigest()
        rep = MemoryRepository(tabs, passport={int(lattice_id): self.passport()},
                               label=f"lattice:{self.name}:{h[:16]}")
        return rep.machine(int(lattice_id))

    def magnets(self) -> List[Element]:
        """Элементы, ставшие магнитами Machine (без дрейфов и резонаторов): индекс j — номер элемента ядра."""
        return [e for e in self.elements if e.kind not in ("drift", "cavity")]

    def apply_match(self, result, deltas: Optional[Dict[str, float]] = None) -> "Lattice":
        """Перенести найденные подгонкой (`synchrotronsim.match`) приращения в элементы решётки. Ручки —
        `element.<тип>.<атр>` (все элементы типа) или `element.#j.<атр>` (магнит j); атрибуты: k1, k2, k3, b<n>/a<n>
        (мультиполь MAD-X), hkick, vkick. Приращения — в тех же нормированных единицах, что силы элементов.
        Элементы одного типа — общие объекты в списке (cell * n), поэтому меняются вместе, как семейство."""
        import re as _re
        d = dict(deltas if deltas is not None else result.deltas)
        mags = self.magnets()
        for name, dv in d.items():
            m = _re.fullmatch(r"element\.(.+)\.([A-Za-z_]\w*)", name)
            if not m:
                raise ValueError(f"ручка {name}: в решётку переносятся только element.<тип|#j>.<атр>")
            sel, attr = m.group(1), m.group(2)
            if sel.startswith("#"):
                targets = [mags[int(sel[1:])]]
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
        return save_machine(self.machine(lattice_id), path, **kw)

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
            "RFCA": "cavity", "RFCW": "cavity", "RFCAVITY": "cavity",
            "DRIF": "drift", "DRIFT": "drift", "EDRIFT": "drift", "CSRDRIFT": "drift", "LSCDRIFT": "drift"}
# переносятся (прочие ненулевые — в report): силы, углы, грани, фриндж, наклон, кики, срезы, ВЧ
_USED = {"L", "ANGLE", "K1", "K2", "K3", "J1", "J2", "J3", "E1", "E2", "TILT", "HGAP", "FINT", "FINT1", "FINT2",
         "EDGE1_EFFECTS", "EDGE2_EFFECTS", "HKICK", "VKICK", "KICK", "N_SLICES", "N_KICKS", "KNL", "ORDER", "VOLT",
         "FREQ", "PHASE"}
_HARMLESS = {"INTEGRATION_ORDER", "SYNCH_RAD", "ISR", "ISR1PART", "USE_RAD_DIST", "ADD_OPENING_ANGLE", "SQRT_ORDER",
             "NONLINEAR", "EXPANSION_ORDER", "GROUP", "EDGE_ORDER", "BORE", "CHANGE_P0", "N_BINS"}


def read_lte(path: str):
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
        for kv in re.finditer(r"([A-Za-z0-9_]+)\s*=\s*(-?[\d.]+(?:[eE][-+]?\d+)?)", body):
            d[kv.group(1).upper()] = float(kv.group(2))
        strs = {k.upper(): v for k, v in re.findall(r'([A-Za-z0-9_]+)\s*=\s*"([^"]*)"', body)}
        if strs:
            d["_str"] = strs
        elems[name] = d
    return elems, lines, order


def expand_line(name: str, lines: Dict[str, list], depth: int = 0) -> List[str]:
    """Развёртка линии: вложенные LINE, `n*ИМЯ`, `-ИМЯ` (обратный порядок)."""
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
        piece = expand_line(t, lines, depth + 1) if t in lines else [t]
        if rev:
            piece = piece[::-1]
        out += piece * n
    return out


def element_from_lte(name: str, p: dict, report: collections.Counter, keep_markers: bool = False):
    """Элемент .lte (параметры p — ключи в верхнем регистре) → Element или None (выброшен). Непереносимое —
    в report («ТИП» — выброшенный тип; «ТИП.ПАРАМЕТР» — неперенесённый ненулевой параметр)."""
    import matrix_tracker as mt
    typ = p["type"]
    kind = _KICKIFY.get(typ)
    if kind is None:
        report[typ] += 1
        L = float(p.get("L", 0.0))
        return Element(name, "drift", L) if L else None
    for k, v in p.items():
        if k not in _USED and k not in _HARMLESS and k not in ("type", "_str") and v:
            report[f"{typ}.{k}"] += 1
    for k in (p.get("_str") or {}):
        report[f"{typ}.{k} (файл)"] += 1
    L = float(p.get("L", 0.0))
    nsl = int(p.get("N_SLICES", p.get("N_KICKS", 0)) or 0)
    tilt = float(p.get("TILT", 0.0))
    if kind == "drift":
        return Element(name, "drift", L)
    if kind == "marker":
        return Element(name, "marker", 0.0) if keep_markers else (Element(name, "drift", L) if L else None)
    if kind == "monitor":
        return Element(name, "monitor", L)
    if kind == "cavity":
        return Element(name, "cavity", L, volt_mv=float(p.get("VOLT", 0.0)) * 1e-6)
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
    return Element(name, kind, L, k1=k1, k2=k2, k3=k3, ksl=jn, tilt=tilt, n_slices=nsl, hkick=hk, vkick=vk)


def from_lte(path: str, line: Optional[str] = None, energy_mev: float = 6000.0,
             rf: Optional[Tuple[float, int]] = None, superperiods: int = 1, keep_markers: bool = False,
             name: Optional[str] = None) -> Lattice:
    """Решётка из .lte: линия line (по умолчанию RING/R/LATTICE/MACHINE/ALL или последняя объявленная),
    элементы — по типам elegant (матричные SBEN/QUAD/… — как киковые: тело ядра всегда симплектическое).
    rf — (МВ, кратность); не задано, а в линии есть RFCA, — напряжение Σ VOLT, кратность — FREQ·C/c."""
    elems, lines, order = read_lte(path)
    if line is None:
        for cand in ("RING", "R", "LATTICE", "MACHINE", "ALL"):
            if cand in lines:
                line = cand
                break
        else:
            line = order[-1] if order else None
    if line is None or line.upper() not in lines:
        raise ValueError(f"линия {line!r} не найдена; есть: {', '.join(sorted(lines)) or '—'}")
    seq = expand_line(line.upper(), lines)
    report = collections.Counter()
    out = []
    for t in seq:
        p = elems.get(t)
        if p is None:
            raise ValueError(f"элемент {t} встречается в линии, но не объявлен")
        e = element_from_lte(t, p, report, keep_markers)
        if e is not None:
            out.append(e)
    lat = Lattice(name or f"{os.path.basename(path)}:{line}", out, energy_mev=energy_mev, rf=rf,
                  superperiods=superperiods, report=dict(report))
    if rf is None:
        cav = [elems[t] for t in seq if _KICKIFY.get(elems[t]["type"]) == "cavity"]
        if cav:
            volt = sum(float(c.get("VOLT", 0.0)) for c in cav) * 1e-6
            freq = float(cav[0].get("FREQ", 0.0))
            harm = int(round(freq * lat.length / 299792458.0)) if freq else 0
            lat.rf = (volt, harm)
    return lat
