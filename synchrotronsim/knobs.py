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
Мультиполи любого порядка: b<n> — нормальный Kₙ, a<n> — скью Jₙ (конвенция MAD-X, Δpx − iΔpy = −L·Σ (Kₙ + iJₙ)(x + iy)ⁿ/n!;
1/мⁿ⁺¹, у элемента нулевой длины — интегральные, 1/мⁿ): полный спектр (b1 ≡ k1, b2 ≡ k2, b3 ≡ k3, a1 = −ks у толстого
элемента), аддитивные — команды DMN<n>/DMS<n> ядра.
Ток обмотки многообмоточного корректора: I_<обмотка> (I_main, I_c1…I_c4) — ПРИРАЩЕНИЕ тока, А, от состояния при
создании ручки; меняет сразу все компоненты обмотки по линейной модели (`synchrotronsim.corrector`). Текущее значение
восстанавливается по полю ядра (МНК по компонентам модели), поэтому RESET и чужие ручки учитываются.
ВЧ: rf.freq (Гц), rf.volt (МВ), rf.phase (°); один резонатор — rf.<cavity_id>.volt|phase|harmonic (свои параметры). Ондулятор: gap (мм, модель undulator_sr: поле полюсов ∝ K(зазор)/K(5 мм)),
field (масштаб поля полюсов). Адреса контуров `act.quad.<сем>.dk`, `act.sext.<сем>.dk2`, `act.oct.<сем>.dk3` —
приращение силы семейства (relative), `act.corr.NNN.hkick|vkick` — кик корректора NNN (порядок kind=kicker).
"""
from __future__ import annotations

import re
from typing import List, Optional, Sequence

import numpy as np

_MP_ATTR = re.compile(r"^([ba])(\d+)$")
_CUR_ATTR = re.compile(r"^I_(main|c\d+|I\d+)$")


def current_attr(attr):
    """Канал тока обмотки I_<w> → имя обмотки или None."""
    m = _CUR_ATTR.match(str(attr))
    return m.group(1) if m else None


def mp_attr(attr):
    """Канал мультиполя b<n> (нормальный Kₙ) / a<n> (скью Jₙ) → (n, skew) или None."""
    m = _MP_ATTR.match(str(attr))
    return (int(m.group(2)), m.group(1) == "a") if m else None


def mp_unit(n):
    return f"1/м^{int(n) + 1}"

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
PARAM_UNITS = {"Bs": "Тл", "ksol": "1/м"}                 # параметры элементов (соленоид); матрица — R11…, C1…
LENS_UNITS = {"lens_K": "м", "lens_sx": "м", "lens_sy": "м", "lens_x0": "м", "lens_y0": "м", "lens_r1": "м",
              "lens_r2": "м", "lens_sz": "м", "lens_z0": "м", "nl_k": "м", "nl_c": "м",   # линзы (вид lens)
              "matter_X0": "м", "matter_t": "м", "matter_dedx": "МэВ/м", "scat_x": "м", "scat_xp": "рад",
              "scat_y": "м", "scat_yp": "рад", "scat_dp": "",                               # вещество (matter)
              "es_Ex": "МВ/м", "es_Ey": "МВ/м",                                             # сепаратор (esep)
              "bb6_K": "м", "bb6_sx": "м", "bb6_sy": "м", "bb6_sz": "м", "bb6_phi": "рад", "bb6_bx": "м",
              "bb6_by": "м", "bb6_ax": "", "bb6_ay": "", "bb6_x0": "м", "bb6_y0": "м"}         # 6D встречный


def param_attr(attr):
    """(ключ ядра, множитель значение/ключ, единицы) ручки-параметра или None: Bs (поле соленоида), ksol = QP·Bs
    (KS соленоида), R11…R66 / C1…C6 / T111…T666 (матричный элемент)."""
    import re
    if attr == "Bs":
        return "Bs", 1.0, "Тл"
    if attr == "ksol":
        import matrix_tracker as mt
        return "Bs", float(mt.QP), "1/м"
    if re.fullmatch(r"C[1-6]|R[1-6]{2}|T[1-6]{3}", attr):
        return attr, 1.0, ""
    if attr in LENS_UNITS:
        return attr, 1.0, LENS_UNITS[attr]
    return None


def _param_default(key):
    return 1.0 if key[0] == "R" and key[1] == key[2] else 0.0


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
        self.mp = mp_attr(attr)
        if attr not in ADD_CHANNELS and attr not in SET_CHANNELS and self.mp is None:
            raise ValueError(f"канал {attr!r}: допустимы {', '.join(list(ADD_CHANNELS) + list(SET_CHANNELS))}, "
                             f"b<n>/a<n> (мультиполь порядка n)")
        self.ring, self.attr = ring, attr
        self.members = np.asarray([int(j) for j in members], int)
        if not len(self.members):
            raise ValueError("ручка без элементов")
        self.name = name or f"element.{attr}"
        self.names = list(names) if names is not None else [f"#{j}" for j in self.members]
        self.unit = mp_unit(self.mp[0]) if self.mp else UNITS[attr]
        self.relative = bool(relative)
        self._base = self._abs()

    def _abs(self) -> np.ndarray:
        if self.mp is not None:                             # полный спектр ядра (свёрнутые k1/k2/k3/ks + полином)
            n, skew = self.mp
            sp = self.ring.multipoles()
            return np.array([float(sp[j][1 if skew else 0][n]) if n < len(sp[j][0]) else 0.0
                             for j in self.members], float)
        if self.attr in ADD_CHANNELS:
            col = ADD_CHANNELS[self.attr][1]
            return np.asarray(self.ring.describe()[col], float)[self.members].copy()
        cmd, default = SET_CHANNELS[self.attr]
        sv = self.ring.set_values()
        return np.array([sv.get((cmd, int(j)), default) for j in self.members], float)

    def _put(self, target: np.ndarray) -> None:
        t = np.asarray(target, float)
        if self.mp is not None or self.attr in ADD_CHANNELS:
            if self.mp is not None:
                from ring_cpp import mp_command
                cmd = mp_command(*self.mp)
            else:
                cmd = ADD_CHANNELS[self.attr][0]
            # ядро прибавляет разность t − текущее; при далёком шаге она округляется, и значение встаёт на 1 ulp
            # мимо цели (reset — не бит в бит). Повтор добирает остаток: он мал и представим точно.
            for _ in range(4):
                d = t - self._abs()
                cmds = [(cmd, int(j), float(x)) for j, x in zip(self.members, d) if x != 0.0]
                if not cmds:
                    break
                self.ring.push_perturb(cmds)
            return
        else:
            cmd = SET_CHANNELS[self.attr][0]
            cmds = [(cmd, int(j), float(x)) for j, x in zip(self.members, t)]
        if cmds:
            self.ring.push_perturb(cmds)


class ParamKnob(_Base):
    """Параметр элементов members (ключ ядра element_params): транзитно (PARAM:<ключ> — RESET снимает, как ручки
    k1…): поле соленоида Bs/ksol, элементы матрицы. get/set — по ring.element_params."""

    def __init__(self, ring, attr: str, members: Sequence[int], name: str = "", names=None, relative=False):
        pa = param_attr(attr)
        if pa is None:
            raise ValueError(f"параметр {attr!r}: Bs, ksol, R11…R66, C1…C6, T111…T666, lens_K, lens_sx, …, nl_k, nl_c")
        self.ring, self.attr = ring, attr
        self.key, self.scale, self.unit = pa
        self.members = np.asarray([int(j) for j in members], int)
        if not len(self.members):
            raise ValueError("ручка без элементов")
        self.name = name or f"element.{attr}"
        self.names = list(names) if names is not None else [f"#{j}" for j in self.members]
        self.relative = bool(relative)
        self._base = self._abs()

    def _abs(self) -> np.ndarray:
        p = self.ring.element_params()
        return np.array([self.scale * float(p[j].get(self.key, _param_default(self.key))) for j in self.members])

    def _put(self, target: np.ndarray) -> None:
        t = np.asarray(target, float)
        self.ring.push_perturb([(f"PARAM:{self.key}", int(j), float(x) / self.scale) for j, x in zip(self.members, t)])


class ApertureKnob(_Base):
    """Камеры элементов members как ручка (скрепер, коллиматор): поле edge — край лезвия (ax у blade±x, ay у
    blade±y), ax, ay — полуоси, dx, dy — сдвиг центра (м). Пишет set_apertures — ПОСТОЯННО (переживает RESET,
    копии наследуют; правила "db" заменяются явным массивом)."""
    _COL = {"ax": 1, "ay": 2, "dx": 3, "dy": 4}

    def __init__(self, ring, field: str, members: Sequence[int], name: str = "", names=None, relative=False):
        self.ring, self.field = ring, field
        self.members = np.asarray([int(j) for j in members], int)
        if not len(self.members):
            raise ValueError("ручка без элементов")
        A = ring.aperture_array()
        if field == "edge":
            cols = []
            for j in self.members:
                sh = int(A[j, 0])
                if sh not in (3, 4, 5, 6):
                    raise ValueError(f"aperture.edge: у элемента #{j} не лезвие (форма {sh})")
                cols.append(1 if sh in (3, 4) else 2)
            self.cols = np.asarray(cols, int)
        elif field in self._COL:
            self.cols = np.full(len(self.members), self._COL[field], int)
        else:
            raise ValueError(f"aperture.{field}: поля edge, ax, ay, dx, dy")
        self.name = name or f"aperture.{field}"
        self.names = list(names) if names is not None else [f"#{j}" for j in self.members]
        self.unit, self.relative = "м", bool(relative)
        self._base = self._abs()

    def _abs(self) -> np.ndarray:
        A = self.ring.aperture_array()
        return np.array([A[j, c] for j, c in zip(self.members, self.cols)], float)

    def _put(self, target: np.ndarray) -> None:
        A = self.ring.aperture_array().copy()
        for j, c, v in zip(self.members, self.cols, np.asarray(target, float)):
            A[j, c] = v
        self.ring.set_apertures(A)


class CurrentKnob(_Base):
    """Ток обмотки многообмоточного корректора у магнитов members: приращение, А (relative всегда). Пишет все
    компоненты обмотки командами DMN/DMS; читает — по полю ядра (МНК по компонентам модели)."""

    def __init__(self, ring, winding: str, members: Sequence[int], name: str = "", names=None, model=None):
        from . import corrector as cr
        import matrix_tracker as mt
        self.ring, self.winding, self.attr = ring, winding, f"I_{winding}"
        self.members = np.asarray([int(j) for j in members], int)
        if not len(self.members):
            raise ValueError("ручка без элементов")
        M = ring.machine
        for j in self.members:
            if winding not in cr.corrector_windings(M, j):
                raise ValueError(f"#{j} ({M.elements.device_type[j]}): нет обмотки {winding} многообмоточного корректора")
        self.model = model or cr.CorrectorModel.load()
        self.qp = float(mt.QP)
        self.leff = np.array([float(M.elements.eff_length[j]) for j in self.members])
        self.name = name or f"element.I_{winding}"
        self.names = list(names) if names is not None else [f"#{j}" for j in self.members]
        self.unit, self.relative = "А", True
        self._f0 = self._fields()
        self._base = np.zeros(len(self.members))

    def _fields(self):
        """Поле по компонентам модели (единицы mat_*) у members сейчас — из спектра ядра."""
        sp = self.ring.multipoles()
        out = []
        for j in self.members:
            K, J = sp[j]
            row = []
            for n, sk in self.model.components:
                v = (J if sk else K)[n] if n < len(K) else 0.0
                row.append((-v if (n == 0 and not sk) else v) / self.qp)
            out.append(row)
        return np.array(out)

    def _abs(self) -> np.ndarray:
        d = self._fields() - self._f0
        out = []
        for k, L in enumerate(self.leff):
            A = self.model.matrix(L)
            x = np.linalg.lstsq(A, d[k], rcond=None)[0]
            out.append(float(x[self.model.windings.index(self.winding)]))
        return np.array(out)

    def get(self) -> np.ndarray:
        return self._abs()

    def _put(self, target: np.ndarray) -> None:
        from . import corrector as cr
        t = np.asarray(target, float)
        d = t - self._abs()
        cmds = []
        for j, x, L in zip(self.members, d, self.leff):
            if x != 0.0:
                cmds += cr.commands(self.model, int(j), {self.winding: float(x)}, float(L), self.qp)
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
    """Ондулятор (прогон полюсов): gap — зазор, мм (поле полюсов ∝ K(зазор)/K(опорный зазор) — по закону ТИПА этого
    ондулятора, если машина несёт типы (конструктор), иначе общая модель undulator_sr); field — масштаб поля
    полюсов (BSCALE; 1 — как собрано)."""

    def __init__(self, ring, gid: str, poles: Sequence[int], attr: str, relative=False):
        if attr not in ("gap", "field"):
            raise ValueError("ручка ондулятора — gap | field")
        self.ring, self.gid, self.attr = ring, gid, attr
        self.poles = [int(p) for p in poles]
        self.name, self.unit, self.relative = f"undulator.{gid}.{attr}", UNITS[attr], bool(relative)
        self.names = [self.name]
        if attr == "gap":
            from .response import _gap_scale_fn, und_params
            self._p = und_params(ring, gid)
            self._fn = _gap_scale_fn(self._p)
        self._base = self._abs()

    def _scale(self) -> float:
        return float(self.ring.set_values().get(("BSCALE", self.poles[0]), 1.0))

    def _abs(self) -> np.ndarray:
        f = self._scale()
        if self.attr == "field":
            return np.array([f])
        from .response import _gap_from_scale, _gap_domain, _gap_ref
        return np.array([_gap_from_scale(f, self._fn, *_gap_domain(self._p), ref=_gap_ref(self._p))])

    def _put(self, target: np.ndarray) -> None:
        v = float(np.ravel(target)[0])
        f = v if self.attr == "field" else float(self._fn(v))
        self.ring.push_perturb([("BSCALE", j, f) for j in self.poles])


class CavityKnob(_Base):
    """Резонатор: rf.<cavity_id>.volt (МВ) | .phase (°) | .harmonic — свой параметр одного резонатора (ядро CAV)."""

    _ATTR = {"volt": "volt_mv", "phase": "phase_deg", "harmonic": "harmonic"}

    def __init__(self, ring, cid: str, attr: str, relative=False):
        if attr not in self._ATTR:
            raise ValueError("ручка резонатора — volt | phase | harmonic")
        self.ring, self.cid, self.attr = ring, str(cid), attr
        self.name = f"rf.{cid}.{attr}"
        self.unit = {"volt": "МВ", "phase": "°", "harmonic": ""}[attr]
        self.names, self.relative = [self.name], bool(relative)
        self._base = self._abs()

    def _abs(self) -> np.ndarray:
        c = {x["id"]: x for x in self.ring.cavities()}.get(self.cid)
        if c is None:
            raise ValueError(f"нет резонатора {self.cid}")
        return np.array([float(c[self._ATTR[self.attr]])])

    def _put(self, target: np.ndarray) -> None:
        self.ring.set_cavity(self.cid, **{self._ATTR[self.attr]: float(np.ravel(target)[0])})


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
    if area == "element" and current_attr(attr):          # ток обмотки корректора I_<w>
        js, _ = idx.select(obj)
        return CurrentKnob(ring, current_attr(attr), js, name=s, names=idx.labels(js))
    rel = bool(relative)
    if area == "element" and param_attr(attr) is not None:     # параметр элемента (соленоид, матрица)
        js, _expand = idx.select(obj)
        return ParamKnob(ring, attr, js, name=s, names=idx.labels(js), relative=rel)
    if area == "element":
        js, _expand = idx.select(obj)                     # [*] и группа — одна векторная ручка по элементам
        return ElementKnob(ring, attr, js, name=s, names=idx.labels(js), relative=rel)
    if area == "rf":
        if obj and attr in CavityKnob._ATTR:               # rf.<резонатор>.volt|phase|harmonic — один резонатор
            return CavityKnob(ring, obj, attr, relative=rel)
        return RfKnob(ring, obj or attr, relative=rel)
    if area == "aperture":                                # aperture.<сел>.edge|ax|ay|dx|dy — камеры (скрепер)
        js, _ = idx.select(obj)
        return ApertureKnob(ring, attr, js, name=s, names=idx.labels(js), relative=rel)
    if area == "undulator":
        und = dict(idx.undulators())
        if obj not in und:
            raise ValueError(f"{s}: нет ондулятора {obj}")
        return UndulatorKnob(ring, obj, und[obj], attr, relative=rel)
    raise ValueError(f"ручка {s!r}: области element, rf, undulator, aperture, act")
