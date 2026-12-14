# -*- coding: utf-8 -*-
"""Матрицы отклика: производные любых наблюдаемых машины по любым её ручкам.

    from synchrotronsim import response as rs
    ring = rs.make_ring(26)                              # кольцо ring_cpp.CppRing по машине или номеру решётки
    R = rs.response(ring,
                    knobs=["element.und_SF2A.k2", "element.und_QF1A[*].dx", "beam.delta"],
                    observables=["optics.xi_x", "optics.xi_y", "obs.ebpm.x"],
                    method="central", around="current")
    R.matrix, R.rows, R.cols          # numpy-матрица (строки — наблюдаемые, столбцы — ручки) и подписи
    R.block("optics.xi_x")            # строки одной наблюдаемой
    R.pinv(rcond=1e-3), R.solve(target)
    ring.response(knobs, observables) # то же методом кольца

Ручка (столбец) — адрес «область.объект.атрибут»:
  element.<сел>.<атр>  k1 — Δk1 в обеих плоскостях (1/м²), k1v — только вертикальный, ks — скью-градиент (1/м²),
                       k2 (1/м³), k3 (1/м⁴); hkick / vkick — кик (рад); dx / dy / dz (м), dyaw / dpitch / droll (рад)
                       — сдвиги и повороты в собственной рамке элемента (как errors.py, живой командой ядра);
                       fse — ошибка поля секторного изгиба (отн.); scale — возбуждение магнита целиком (отн.: у
                       секторного изгиба — всё поле, у прямого мультиполя — все силы ×(1+v)); bscale — масштаб изгиба
                       полюса ондулятора (отн.).
  rf.freq (Гц) | rf.volt (МВ) | rf.phase (°)          ВЧ (кольцо с rf; отклик орбиты на частоту — dims=6)
  rf.<cavity_id>.volt | .phase | .harmonic             один резонатор (свои параметры, CppRing.set_cavity)
  beam.delta                                           импульс частицы: орбита и оптика при δ (только dims=4)
  undulator.<und_NN>.gap (мм) | .field (отн.)          зазор / поле полюсов ондулятора (модель undulator_sr)
  device.<экземпляр>.field (отн.)                      поле полюсов вставки DeviceType (BSCALE её изгибов)
  design.<instance_id>.<mat_G|mat_Gv|mat_S|mat_O>      проектная сила обмотки (ячейка БД): Δk = QP·Δполе, QP — как ядро
  Knob(name, apply, step, unit)                        своя ручка: apply(ring, v) докладывает отклонение v

Селектор элементов <сел> (ручки и наблюдаемые):
  #12            элемент по индексу (строка j track_elements — выход элемента j; plane — плоскость наблюдения);
  SP01.und_QF1A  имя элемента в адресном пространстве (SP<nn>.<dev>[.<k>], как в кокпите и control.bpm_map);
  und_QF1A       все элементы этого типа устройства — для ручки ОДНА общая (семейство на одном питании);
  fam:und_DL1A   семейство (тип без номера среза); kind:sext — все элементы вида; inst:<id> — по instance_id;
  und_SF*        шаблон по типу устройства (fnmatch); all — все строки; group:<id> — жёсткая группа машины
                 (element_groups); QF,QD,#12 — объединение селекторов через запятую;
  …[*]           раскрыть в отдельные ручки по элементам: element.und_QF1A[*].k1 → по столбцу на элемент.

Наблюдаемая (блок строк):
  orbit.<x|px|y|py|ct|delta>[@сел]   замкнутая орбита (без @ — в BPM kind=monitor); ct — путь (м)
  obs.ebpm.x | obs.ebpm.y            орбита в BPM (как у контуров control)
  optics.<beta_x|beta_y|alpha_x|alpha_y|eta_x|eta_xp|eta_y|eta_yp|mu_x|mu_y>[@сел]   mu — набег/2π
  optics.<nux|nuy>                   полные частоты; optics.<xi_x|xi_y> — хроматизм dν/dδ (кольцо без ВЧ);
  optics.alphac                      уплотнение орбит
  optics.<adts_xx|adts_xy|adts_yx|adts_yy>   dνx/dJx, dνx/dJy, dνy/dJx, dνy/dJy (трекинг + NAFF, кольцо без ВЧ)
  coupling.<f1001|f1010>[@сел]       RDT связи (комплексные: строки :re и :im); coupling.cminus — |C⁻|
  rdt.<h…|f…>[@сел]                  резонансные члены synchrotronsim.rdt (h — у плоскости; f — у плоскости или @)
  rad.<U0|Jx|Jy|Js|taux|tauy|taudelta|ex0|Sdelta0|I1…I5|alphac>   интегралы излучения (аналитика по описанию ядра)
  beam.<emit_x|emit_y|emit_z>        собственные эмиттансы (кольцо radiation="mean" с ВЧ, dims=6)
  Observable(name, fn, unit)         своя: fn(ctx) → массив (ctx.ring, ctx.co, ctx.orbit, ctx.R, ctx.twiss, …)

Методы: "central" (по умолчанию, ±h), "fd" (+h), "fd4" (±h, ±2h — 4-й порядок), "analytic" (кики элементов без
поля → орбита по матрицам переноса, как LOCO; прочие столбцы — центральной разностью), "auto" (= "analytic").
around: "current" — около текущего состояния кольца (базовые и транзитные возмущения, ВЧ, энергия); "clean" —
около кольца без живых возмущений. Кольцо после вызова — ровно в прежнем состоянии. Столбцы считаются
параллельно на копиях кольца (бэкенд ext) — бит-в-бит как последовательно. cache=True — кэш на диске по отпечатку
ТЕКУЩЕГО состояния ядра (геометрия, силы, кики, ВЧ, энергия), а не по номеру решётки.
"""
from __future__ import annotations

import fnmatch
import hashlib
import math
import os
import pickle
import sys
import time
from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

os.environ.setdefault("SS_SECTOR", "1")       # секторное тело изгибов (как анализ и контуры проекта) — до ядра

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CACHE_DIR = os.path.join(ROOT, "workspace", "results", "response")
C_LIGHT = 299792458.0
MC2_MEV = 0.51099895069
METHODS = ("central", "fd", "fd4", "analytic", "auto")
AROUND = ("current", "clean")

# ручки элемента: шаг по умолчанию, единицы. Орбитные ручки (кики, поперечные сдвиги) — по замеру на реш. 26:
# центральная разность ошибается на ≈ 1,9·10⁻⁴·(h/10⁻⁵ рад)² (кубическая часть отклика орбиты — секступоли),
# шум замкнутой орбиты (CO_FLOOR 10⁻¹¹ м) даёт ≈ 6·10⁻⁶ при h ≲ 10⁻⁶; шаг 2·10⁻⁶ — оба ~10⁻⁵. Точнее:
# method="fd4" с шагом 10⁻⁵ (10⁻⁶) или "analytic" для киков элементов без поля (точно).
# Шаги сил — по замеру шума (реш. 26): частоты из матриц оборота шумят на ~10⁻⁸, хроматизм (схема по δ с шагом
# 10⁻³) — на ~2·10⁻⁵, поэтому ∂ν/∂k1 одного квадруполя при Δk1 = 10⁻⁴ врёт на 3·10⁻⁴, а ∂ξ/∂k2 при Δk2 = 10⁻²
# — на 3 %; при Δk1 = 10⁻³ и Δk2 = 1 — 10⁻⁴ и меньше (квадратичная часть гасится центральной разностью).
ELEMENT_ATTRS = {
    "k1": (1e-3, "1/м²"), "k1v": (1e-3, "1/м²"), "ks": (1e-3, "1/м²"), "k2": (1.0, "1/м³"), "k3": (10.0, "1/м⁴"),
    "hkick": (2e-6, "рад"), "vkick": (2e-6, "рад"),
    "dx": (2e-6, "м"), "dy": (2e-6, "м"), "dz": (1e-4, "м"),
    "dyaw": (1e-4, "рад"), "dpitch": (1e-4, "рад"), "droll": (1e-3, "рад"),
    "fse": (1e-4, ""), "scale": (1e-3, ""), "bscale": (1e-3, ""),
}
from .knobs import ADD_CHANNELS as _ADD_CH, SET_CHANNELS as _SET_CH          # каналы ядра — одна таблица с живыми ручками
from .knobs import mp_attr as _mp_attr, mp_unit as _mp_unit, current_attr as _current_attr
CURRENT_STEP = 1e-2                                      # шаг тока обмотки корректора, А (линейная модель)


def _element_attr(attr):
    """(шаг, единицы) канала элемента: таблица ELEMENT_ATTRS или мультиполь b<n>/a<n> (MAD-X Kₙ/Jₙ). Шаг мультиполя:
    K₀ — 1e-5 1/м (≈ кик 2e-6 рад на 0,2 м), K₁ — 1e-3, Kₙ — 10ⁿ⁻² (n ≥ 2: совпадает с k2 = 1, k3 = 10)."""
    if attr in ELEMENT_ATTRS:
        return ELEMENT_ATTRS[attr]
    from .knobs import param_attr
    pa = param_attr(attr)
    if pa is not None:                                    # параметр элемента: соленоид Bs/ksol, матрица R/C/T
        return ({"Bs": 1e-4, "ksol": 1e-3, "lens_K": 1e-6, "lens_sx": 1e-7, "lens_sy": 1e-7, "lens_x0": 1e-7,
                 "lens_y0": 1e-7, "lens_r1": 1e-7, "lens_r2": 1e-7, "lens_sz": 1e-5, "lens_z0": 1e-5, "nl_k": 1e-6,
                 "nl_c": 1e-5, "matter_X0": 1e-4, "matter_t": 1e-6, "matter_dedx": 1e-3, "es_Ex": 1e-4,
                 "es_Ey": 1e-4,
                 "bb6_K": 1e-6, "bb6_sx": 1e-7, "bb6_sy": 1e-7, "bb6_sz": 1e-5, "bb6_phi": 1e-5, "bb6_bx": 1e-4,
                 "bb6_by": 1e-4, "bb6_x0": 1e-7, "bb6_y0": 1e-7}.get(attr, 1e-5),
                pa[2])
    if _current_attr(attr):
        return (CURRENT_STEP, "А")
    mp = _mp_attr(attr)
    if mp is None:
        return None
    n = mp[0]
    return ((1e-5 if n == 0 else 1e-3 if n == 1 else 10.0 ** (n - 2)), _mp_unit(n))
_ADD_CMD = {a: c for a, (c, _col) in _ADD_CH.items()}
_MIS_CMD = {a: _SET_CH[a][0] for a in ("dx", "dy", "dz", "dyaw", "dpitch", "droll")}
RF_ATTRS = {"freq": (1.0, "Гц"), "volt": (1e-2, "МВ"), "phase": (1e-2, "°")}
UND_ATTRS = {"gap": (1e-2, "мм"), "field": (1e-4, "")}
# Проектные силы БД заданы на суррогатной энергии трекинга (γ ≈ 7, память energy-convention-surrogate-gamma): ядро
# переводит их в k постоянным QP = q/p₀ = matrix_tracker.QP (≈ −84,9), а не через Bρ проектной энергии кольца.
# Шаги ≈ шагам k1/k2/k3, делённым на |QP|.
DESIGN_ATTRS = {"mat_G": (1e-5, "Тл/м", "DK"), "mat_Gv": (1e-5, "Тл/м", "DKV"), "mat_S": (1e-2, "Тл/м²", "DK2"),
                "mat_O": (0.1, "Тл/м³", "DK3")}
DELTA_STEP = 1e-4
ID_POLE_DEVS = ("und_UPP", "und_UPM", "und_UE0", "und_UE1")   # полюса ондуляторов (как control.ring_model)
GAP_REF_MM = 5.0                                             # зазор, при котором полюса собраны (BSCALE 1)
FIELDLESS = ("kicker", "corrector", "monitor", "drift", "marker", "")

_ORBIT = {"x": (0, "м"), "px": (1, "рад"), "y": (2, "м"), "py": (3, "рад"), "ct": (4, "м"), "delta": (5, "")}
_TWISS = {"beta_x": ("betax", "м"), "beta_y": ("betay", "м"), "alpha_x": ("alphax", ""), "alpha_y": ("alphay", ""),
          "eta_x": ("etax", "м"), "eta_xp": ("etaxp", ""), "eta_y": ("etay", "м"), "eta_yp": ("etayp", ""),
          "mu_x": ("psix", ""), "mu_y": ("psiy", "")}
_ADTS = ("adts_xx", "adts_xy", "adts_yx", "adts_yy")
_RAD_UNITS = {"U0": "МэВ", "taux": "с", "tauy": "с", "taudelta": "с", "ex0": "м·рад", "ey0": "м·рад", "Sdelta0": "", "Jx": "",
              "Jy": "", "Js": "", "alphac": ""}


# ============================================================================== ручки и наблюдаемые
@dataclass
class Knob:
    """Ручка-столбец. apply(ring, v) докладывает в кольцо отклонение v от базы (перед каждым вызовом кольцо
    откатывается к базе — отменять не нужно). step — шаг разности, unit — единицы v.
    kick = (плоскость "x"|"y", ((элемент, длина), …)) — ручка-кик элементов без поля: для метода "analytic";
    context = "delta" — ручка контекста (импульс частицы): кольцо не трогает, сдвигает δ оценки."""
    name: str
    apply: Optional[Callable[[Any, float], None]]
    step: float
    unit: str = ""
    kick: Optional[Tuple[str, Tuple[Tuple[int, float], ...]]] = None
    context: str = ""
    key: Optional[str] = None          # для кэша: своя ручка кэшируется, только если задан ключ
    builtin: bool = False              # построена из адреса (expand_knobs) — кэшируется по имени


@dataclass
class Observable:
    """Наблюдаемая — блок строк. fn(ctx) → массив (вещественный или комплексный; комплексный даёт строки :re и :im).
    labels — подписи строк блока (без имени), unit — единицы. orbit = (строки, компонента) — наблюдаемая-орбита
    (для метода "analytic")."""
    name: str
    fn: Callable[["Ctx"], Any]
    unit: str = ""
    labels: Optional[List[str]] = None
    orbit: Optional[Tuple[np.ndarray, int]] = None
    key: Optional[str] = None
    builtin: bool = False
    traj: Optional[Tuple[np.ndarray, int]] = None       # (строки, компонента) — траектория первого прохода


# ============================================================================== кольцо
def make_ring(machine=26, nsl=8, radiation="off", rf=False, particle=None, **kw):
    """Кольцо ring_cpp.CppRing для откликов: машина (Machine) или номер решётки из хранилища; энергия и ВЧ — из
    паспорта машины. rf=True — ВЧ установки (dict — свои параметры); radiation — off | mean | quantum; particle —
    частица пучка (synchrotronsim.particles; None — из паспорта машины, нет — электрон)."""
    import ring_cpp
    from synchrotronsim.machines import info_of
    if isinstance(machine, (int, np.integer, str)):
        from synchrotronsim.store import open_store
        m = open_store().machine(int(machine))
    else:
        m = machine
    inf = info_of(m)
    if rf:
        kw["rf"] = dict(volt_mv=inf["rf"][0], harmonic=inf["rf"][1]) if rf is True else dict(rf)
    if particle is not None:                                # частица — в паспорт: кольцо и его копии (clone) — с ней
        from synchrotronsim.model import with_particle
        m = with_particle(m, particle)
    return ring_cpp.CppRing(lattice=int(m.lattice_id), machine=m, design_mev=float(inf["energy_mev"]),
                            nsl=nsl, order=4, radiation=radiation, **kw)


# ============================================================================== имена и селекторы элементов
def _family(dev):
    from synchrotronsim.machines import family
    return family(dev)


class Index:
    """Имена, группы и селекторы элементов кольца. Имя элемента — SP<nn>.<dev>[.<k>]: номер суперпериода по s
    (10 суперпериодов у СИЛА — control.bpm_map.DEFAULT_SP) и порядковый номер при повторе типа в нём — ровно
    как control.bpm_map.magnet_entries (адресное пространство кокпита)."""

    def __init__(self, ring, n_superperiods=None):
        self.ring = ring
        self.n = int(ring.n_mag)
        self.devs = [str(d) if d else "el" for d in ring.names]
        self.kinds = [str(k or "") for k in ring.kinds]
        if n_superperiods is None:
            from .machines import sp_count
            n_superperiods = sp_count(int(getattr(ring, "lattice", 0) or 0), getattr(ring, "_machine", None))
        self.n_sp = int(n_superperiods)
        self._names = None
        self._by_name = None
        self._inst = None

    def _cell_names(self):
        """Имена по супериодам машины (element_groups вида cell — lt.Cell конструктора): «<ячейка>.<тип>», повтор
        типа в ячейке — «.<k>»; вне ячеек — «<тип>» или «<тип>[k]» (k-й вдоль кольца) — как Lattice.addresses.
        None — ячеек нет."""
        from collections import Counter, defaultdict
        M = getattr(self.ring, "machine", None)
        cells = [g for g in (getattr(M, "groups", ()) or ()) if str(getattr(g, "kind", "")) == "cell"]
        if not cells:
            return None
        cell_of, nth = {}, {}
        for g in cells:
            js = self.group(g.group_id)
            if 0 in js and self.n - 1 in js and len(js) < self.n:   # ячейка, разрезанная плоскостью старта
                js = list(dict.fromkeys(self.element_of_instance(i) for i in g.instance_ids))   # (Facility(start=…)):
            seen = defaultdict(int)                                   # повторы — по ходу пучка от НАЧАЛА ячейки
            for j in js:
                cell_of[j] = str(g.group_id)
                seen[self.devs[j]] += 1
                nth[j] = seen[self.devs[j]]
        per_cell = Counter((cell_of[i], self.devs[i]) for i in range(self.n) if i in cell_of)
        total = Counter(self.devs)
        seen_a = defaultdict(int)
        out = []
        for i in range(self.n):
            d = self.devs[i]
            seen_a[d] += 1
            if i in cell_of:
                c = cell_of[i]
                out.append(f"{c}.{d}" if per_cell[(c, d)] == 1 else f"{c}.{d}.{nth[i]}")
            else:
                out.append(d if total[d] == 1 else f"{d}[{seen_a[d]}]")
        return out

    @property
    def names(self):
        if self._names is None:
            cn = self._cell_names()
            if cn is not None:
                self._names = cn
                self._by_name = {nm: i for i, nm in enumerate(cn)}
                return self._names
            from collections import defaultdict
            per_s = float(self.ring.circumference) / max(1, self.n_sp)
            s_out = self.ring.s_out
            sp = [max(1, min(self.n_sp, int(float(s_out[i]) / per_s) + 1)) for i in range(self.n)]
            counts = defaultdict(int)
            for i in range(self.n):
                counts[(sp[i], self.devs[i])] += 1
            seen = defaultdict(int)
            out = []
            for i in range(self.n):
                key = (sp[i], self.devs[i]); seen[key] += 1
                out.append(f"SP{sp[i]:02d}.{self.devs[i]}" if counts[key] == 1
                           else f"SP{sp[i]:02d}.{self.devs[i]}.{seen[key]}")
            self._names = out
            self._by_name = {nm: i for i, nm in enumerate(out)}
        return self._names

    def name(self, j):
        return "plane" if int(j) == self.n else self.names[int(j)]

    def _name_map(self):
        _ = self.names
        return self._by_name

    def labels(self, rows):
        return [self.name(j) for j in rows]

    def monitors(self):
        """Строки BPM (kind=monitor) — как orbit_infer.monitor_rows."""
        return np.array([i for i, k in enumerate(self.kinds) if k == "monitor"], int)

    def _instances(self):
        if self._inst is None:
            M = self.ring.machine
            E, I = M.elements, M.instances
            d = {}
            for j in range(len(E)):
                for iid in I.instance_id[E.members(j)]:
                    d[str(iid)] = j
            self._inst = d
        return self._inst

    def element_of_instance(self, iid):
        d = self._instances()
        if str(iid) not in d:
            raise ValueError(f"нет элемента с instance_id={iid}")
        return d[str(iid)]

    def group(self, gid):
        """Элементы жёсткой группы машины (таблица element_groups: group_id → instance_ids)."""
        for g in getattr(self.ring.machine, "groups", ()):
            if str(g.group_id) == str(gid):
                return sorted({self.element_of_instance(i) for i in g.instance_ids})
        raise ValueError(f"нет группы {gid!r} (element_groups машины)")

    def select(self, sel, rows=False):
        """Селектор → (индексы, раскрыть ли по элементам). rows=True — допускаются строки plane (n_mag) и all.
        Объединение — через запятую: «QF,QD,#12» (порядок первого появления, без повторов)."""
        s = str(sel).strip()
        expand = s.endswith("[*]")
        if expand:
            s = s[:-3]
        if "," in s:
            idx = []
            for part in s.split(","):
                if part.strip():
                    for j in self.select(part.strip(), rows=rows)[0]:
                        if j not in idx:
                            idx.append(j)
            return idx, expand
        if s.startswith("#"):
            idx = [int(s[1:])]
        elif s.startswith("kind:"):
            idx = [j for j, k in enumerate(self.kinds) if k == s[5:]]
        elif s.startswith("fam:"):
            f = s[4:]
            idx = [j for j, d in enumerate(self.devs) if _family(d) == f or d == f]
        elif s.startswith("inst:"):
            idx = [self.element_of_instance(s[5:])]
        elif s.startswith("group:"):
            idx = self.group(s[6:])
        elif s == "all":
            idx = list(range(self.n + 1 if rows else self.n))
        elif s == "plane":
            if not rows:
                raise ValueError("селектор plane — только для наблюдаемых (строка плоскости наблюдения)")
            idx = [self.n]
        elif s in self._name_map():
            idx = [self._by_name[s]]
        elif any(ch in s for ch in "*?["):
            idx = [j for j, d in enumerate(self.devs) if fnmatch.fnmatchcase(d, s)]
            if not idx and "." in s:                       # шаблон по именам: SP*.QF1A
                idx = [j for j, nm in enumerate(self.names) if fnmatch.fnmatchcase(nm, s)]
        else:
            idx = [j for j, d in enumerate(self.devs) if d == s]
        bad = [j for j in idx if not (0 <= j <= (self.n if rows else self.n - 1))]
        if bad:
            raise ValueError(f"селектор {sel!r}: нет элемента #{bad[0]} (элементов {self.n})")
        if not idx:
            raise ValueError(f"селектор {sel!r}: элементов нет (тип устройства, имя SP<nn>.<dev>, #индекс, "
                             f"fam:, kind:, inst:, group:, шаблон, список через запятую)")
        return idx, expand

    def undulators(self):
        """[(und_NN, [индексы полюсов])] — прогоны полюсов ID_POLE_DEVS по s (как control.ring_model.id_devices)."""
        runs, cur = [], []
        for i, d in enumerate(self.devs):
            if d in ID_POLE_DEVS or _family(d) in ID_POLE_DEVS:
                cur.append(i)
            elif cur:
                runs.append(cur); cur = []
        if cur:
            runs.append(cur)
        return [(f"und_{k + 1:02d}", r) for k, r in enumerate(runs)]


def _split_addr(addr):
    """«область.объект.атрибут»: область — до первой точки, атрибут — после последней, объект — между."""
    s = str(addr).strip()
    area, _, rest = s.partition(".")
    obj, _, attr = rest.rpartition(".")
    return area, obj, attr


# ============================================================================== построение ручек
def _step(step, name, attr, default):
    if step is None:
        return float(default)
    if isinstance(step, dict):
        for k in (name, attr):
            if k in step:
                return float(step[k])
        return float(default)
    return float(step)


def _undulator_sr():
    p = os.path.join(ROOT, "undulators")
    if p not in sys.path:
        sys.path.insert(0, p)
    import undulator_sr
    return undulator_sr


def und_params(ring, gid):
    """Параметры модели ондулятора gid (und_NN) по ТИПУ, который несёт машина кольца (Machine.undulator_params:
    объект как undulator_sr.P), или None — машина без типов (БД): потребитель берёт общую модель undulator_sr.P."""
    m = getattr(ring, "machine", None) if not hasattr(ring, "undulator_params") else ring
    if m is None or not getattr(m, "undulator_types", ()):
        return None
    return m.undulator_params(str(gid))


def _gap_ref(p=None):
    """Зазор, при котором полюса собраны (BSCALE 1): опорный зазор типа ондулятора p (und_params), без типа —
    общей модели (undulator_sr.P.gap_ref; у ондуляторов СИЛА — GAP_REF_MM = 5 мм)."""
    return float(getattr(_undulator_sr().P if p is None else p, "gap_ref", GAP_REF_MM))


def _gap_scale_fn(p=None):
    """Множитель поля полюсов f(g) = K(g)/K(gap_ref) по закону зазора типа p (None — общая модель P)."""
    sr = _undulator_sr()
    q = sr.P if p is None else p
    k_ref = float(sr.K_of_B0(sr.B0_of_gap(_gap_ref(p), q), q))
    return lambda g: float(sr.K_of_B0(sr.B0_of_gap(float(g), q), q)) / k_ref


def _gap_domain(p=None):
    """Область закона зазора, мм: таблица — её края, экспонента — [1, 200] (как прежде)."""
    d = getattr(_undulator_sr().P if p is None else p, "gap_domain", None)
    return (float(d[0]), float(d[1])) if d else (1.0, 200.0)


def _gap_from_scale(f, fn, lo=1.0, hi=200.0, ref=None):
    """Зазор с масштабом поля f (поле падает с зазором) — бисекция на [lo, hi]; ref — опорный зазор (f = 1)."""
    if abs(f - 1.0) < 1e-12:
        return _gap_ref() if ref is None else float(ref)
    flo, fhi = fn(lo), fn(hi)
    if not (min(flo, fhi) <= f <= max(flo, fhi)):
        raise ValueError(f"масштаб поля полюсов {f} вне модели зазора [{lo}, {hi}] мм")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if (fn(mid) - f) * (flo - f) > 0:
            lo, flo = mid, fn(mid)
        else:
            hi = mid
        if hi - lo < 1e-12:
            break
    return 0.5 * (lo + hi)


def _element_knob(name, js, attr, ring, sv, mags, step):
    js = tuple(int(j) for j in js)
    unit = _element_attr(attr)[1]
    from .knobs import param_attr, _param_default
    pa = param_attr(attr)
    if pa is not None:                                   # параметр элемента — транзитно PARAM:<ключ> (база + v)
        key, scale, _ = pa
        pr = ring.element_params()
        base = {j: float(pr[j].get(key, _param_default(key))) for j in js}

        def apply(r, v, js=js, key=key, scale=scale, base=base):
            r.push_perturb([(f"PARAM:{key}", j, base[j] + v / scale) for j in js])
        return Knob(name, apply, step, unit)
    w = _current_attr(attr)
    if w is not None:                                    # ток обмотки корректора: все компоненты по линейной модели
        from . import corrector as cr
        import matrix_tracker as mt
        model = cr.CorrectorModel.load()
        M = ring.machine
        for j in js:
            if w not in cr.corrector_windings(M, j):
                raise ValueError(f"{name}: у #{j} ({M.elements.device_type[j]}) нет обмотки {w}")
        leff = {j: float(M.elements.eff_length[j]) for j in js}
        qp = float(mt.QP)

        def apply(r, v, js=js, w=w, model=model, leff=leff, qp=qp):
            r.push_perturb([c for j in js for c in cr.commands(model, j, {w: v}, leff[j], qp)])
        return Knob(name, apply, step, unit)
    mp = _mp_attr(attr)
    if mp is not None:                                   # мультиполь b<n>/a<n>: Δ к Kₙ/Jₙ (аддитивная команда ядра)
        from ring_cpp import mp_command
        cmd = mp_command(*mp)

        def apply(r, v, js=js, cmd=cmd):
            r.push_perturb([(cmd, j, v) for j in js])
        return Knob(name, apply, step, unit)
    if attr in _ADD_CMD:
        cmd = _ADD_CMD[attr]

        def apply(r, v, js=js, cmd=cmd):
            r.push_perturb([(cmd, j, v) for j in js])
        return Knob(name, apply, step, unit)
    if attr in ("hkick", "vkick"):
        cmd = "KICK" if attr == "hkick" else "VKICK"
        base = {j: sv.get((cmd, j), 0.0) for j in js}

        def apply(r, v, js=js, cmd=cmd, base=base):
            r.push_perturb([(cmd, j, base[j] + v) for j in js])
        kick = None
        if all(not getattr(mags[j], "sector", False) and not _has_field(mags[j]) for j in js):
            kick = ("x" if attr == "hkick" else "y", tuple((j, float(mags[j].L)) for j in js))
        return Knob(name, apply, step, unit, kick=kick)
    if attr in _MIS_CMD:
        cmd = _MIS_CMD[attr]
        base = {j: sv.get((cmd, j), 0.0) for j in js}

        def apply(r, v, js=js, cmd=cmd, base=base):
            r.push_perturb([(cmd, j, base[j] + v) for j in js])
        return Knob(name, apply, step, unit)
    if attr == "fse":
        bad = [j for j in js if not getattr(mags[j], "sector", False)]
        if bad:
            raise ValueError(f"{name}: fse — только у секторного изгиба (#{bad[0]} не сектор)")
        base = {j: sv.get(("FSE", j), 0.0) for j in js}

        def apply(r, v, js=js, base=base):
            r.push_perturb([("FSE", j, base[j] + v) for j in js])
        return Knob(name, apply, step, unit)
    if attr == "bscale":
        bad = [j for j in js if str(mags[j].kind) not in ("dipole", "dq")]
        if bad:
            raise ValueError(f"{name}: bscale — только у изгиба (dipole/dq), #{bad[0]} — {mags[bad[0]].kind}")
        base = {j: sv.get(("BSCALE", j), 1.0) for j in js}

        def apply(r, v, js=js, base=base):
            r.push_perturb([("BSCALE", j, base[j] + v) for j in js])
        return Knob(name, apply, step, unit)
    if attr == "scale":
        plan = []
        for j in js:
            m = mags[j]
            if getattr(m, "sector", False):
                plan.append(("FSE", j, sv.get(("FSE", j), 0.0)))
                continue
            if float(getattr(m, "theta0", 0.0) or 0.0) and not getattr(m, "kick_sector", False):
                raise ValueError(f"{name}: scale — изгиб #{j} не секторный (у «ящика» поле изгиба не масштабируется)")
            k1, k1v = float(m.k1 or 0.0), float(m.k1v or 0.0)
            for cmd, val in (("DK", k1), ("DKV", k1v - k1), ("DSK", float(m.ks or 0.0)), ("DK2", float(m.k2 or 0.0)),
                             ("DK3", float(m.k3 or 0.0))):
                if val:
                    plan.append((cmd, j, val))
            for n, (kn, jn) in enumerate(zip(getattr(m, "mpK", ()) or (), getattr(m, "mpJ", ()) or ())):
                if kn:                                   # полином мультиполей (несвёрнутая часть) — тем же масштабом
                    plan.append((f"DMN{n}", j, float(kn)))
                if jn:
                    plan.append((f"DMS{n}", j, float(jn)))

        def apply(r, v, plan=tuple(plan)):
            r.push_perturb([(c, j, (1.0 + b) * (1.0 + v) - 1.0) if c == "FSE" else (c, j, v * b)
                            for c, j, b in plan])
        return Knob(name, apply, step, unit)
    raise ValueError(f"{name}: атрибут {attr!r} элемента не поддержан (допустимы {', '.join(ELEMENT_ATTRS)})")


def _has_field(m):
    return any(float(getattr(m, a, 0.0) or 0.0) for a in ("k1", "k1v", "k2", "k3", "ks", "theta0")) \
        or bool(getattr(m, "mp_on", False)) or str(getattr(m, "kind", "") or "") not in FIELDLESS


def expand_knobs(ring, knobs, step=None, idx=None):
    """Ручки как объекты Knob (с раскрытием [*]) около ТЕКУЩЕГО состояния кольца."""
    if isinstance(knobs, (str, Knob)):
        knobs = [knobs]
    idx = idx or Index(ring)
    mags = ring.mags
    sv = ring.set_values()
    out = []
    for spec in knobs:
        if isinstance(spec, Knob):
            out.append(spec)
            continue
        if not isinstance(spec, str):
            raise TypeError(f"ручка {spec!r}: строка-адрес или Knob")
        start = len(out)
        _knob_from_addr(spec.strip(), ring, idx, mags, sv, step, out)
        for k in out[start:]:
            k.builtin = True
    names = [k.name for k in out]
    dup = {n for n in names if names.count(n) > 1}
    if dup:
        raise ValueError(f"ручки повторяются: {sorted(dup)[:3]}")
    return out


def _knob_from_addr(s, ring, idx, mags, sv, step, out):
    """Ручка(и) по адресу s — в список out."""
    if True:
        area, obj, attr = _split_addr(s)
        if area == "element":
            ea = _element_attr(attr)
            if ea is None:
                raise ValueError(f"{s}: атрибут {attr!r} элемента не поддержан (допустимы {', '.join(ELEMENT_ATTRS)}, "
                                 f"b<n>/a<n> — мультиполь порядка n)")
            js, expand = idx.select(obj)
            h = _step(step, s, attr, ea[0])
            if expand:
                for j in js:
                    nm = f"element.{idx.name(j)}.{attr}"
                    out.append(_element_knob(nm, [j], attr, ring, sv, mags, _step(step, nm, attr, h)))
            else:
                out.append(_element_knob(s, js, attr, ring, sv, mags, h))
        elif area == "rf" and obj and attr in ("volt", "phase", "harmonic"):   # один резонатор (свои V, φ, h)
            if not ring.rf:
                raise ValueError(f"{s}: кольцо без ВЧ (make_ring(..., rf=True))")
            cur = {c["id"]: c for c in ring.cavities()}
            if obj not in cur:
                raise ValueError(f"{s}: нет резонатора {obj}")
            key = {"volt": "volt_mv", "phase": "phase_deg", "harmonic": "harmonic"}[attr]
            v0 = float(cur[obj][key])
            hh = _step(step, s, attr, {"volt": 1e-3, "phase": 1e-2, "harmonic": 1e-3}[attr])
            ap = (lambda r, v, obj=obj, key=key, v0=v0: r.set_cavity(obj, **{key: v0 + v}))
            out.append(Knob(s, ap, hh, {"volt": "МВ", "phase": "°", "harmonic": ""}[attr]))
        elif area == "rf":
            attr = obj or attr
            if attr not in RF_ATTRS:
                raise ValueError(f"{s}: ручка ВЧ — rf.freq | rf.volt | rf.phase")
            if not ring.rf:
                raise ValueError(f"{s}: кольцо без ВЧ (make_ring(..., rf=True))")
            h = _step(step, s, attr, RF_ATTRS[attr][0])
            if attr == "freq":
                f0 = float(ring.rf_frequency())
                ap = (lambda r, v, f0=f0: r.set_rf(freq_hz=f0 + v))
            elif attr == "volt":
                v0 = float(ring.rf.get("volt_mv") or 0.0)
                ap = (lambda r, v, v0=v0: r.set_rf(volt_mv=v0 + v))
            else:
                p0 = float(ring.rf.get("phase_deg") or 0.0)
                ap = (lambda r, v, p0=p0: r.set_rf(phase_deg=p0 + v))
            out.append(Knob(f"rf.{attr}", ap, h, RF_ATTRS[attr][1]))
        elif area == "beam" and (obj or attr) == "delta":
            out.append(Knob("beam.delta", None, _step(step, s, "delta", DELTA_STEP), "", context="delta"))
        elif area == "undulator":
            if attr not in UND_ATTRS:
                raise ValueError(f"{s}: ручка ондулятора — undulator.<und_NN>.gap | .field")
            und = dict(idx.undulators())
            gids = sorted(und) if obj in ("*", "all") else [obj]
            for gid in gids:
                if gid not in und:
                    raise ValueError(f"{s}: нет ондулятора {gid} (есть {', '.join(sorted(und)[:5])}…)")
                poles = tuple(und[gid])
                f0 = sv.get(("BSCALE", poles[0]), 1.0)
                nm = f"undulator.{gid}.{attr}"
                h = _step(step, nm, attr, UND_ATTRS[attr][0])
                if attr == "field":
                    ap = (lambda r, v, poles=poles, f0=f0: r.push_perturb([("BSCALE", j, f0 + v) for j in poles]))
                else:
                    up = und_params(ring, gid)                 # тип ЭТОГО ондулятора (машина конструктора)
                    fn = _gap_scale_fn(up)
                    g0 = _gap_from_scale(f0, fn, *_gap_domain(up), ref=_gap_ref(up))
                    ap = (lambda r, v, poles=poles, g0=g0, fn=fn:
                          r.push_perturb([("BSCALE", j, fn(g0 + v)) for j in poles]))
                out.append(Knob(nm, ap, h, UND_ATTRS[attr][1]))
        elif area == "design":
            if attr not in DESIGN_ATTRS:
                raise ValueError(f"{s}: проектная сила — design.<instance_id>.mat_G | mat_Gv | mat_S | mat_O")
            j = idx.element_of_instance(obj)
            d0, unit, cmd = DESIGN_ATTRS[attr]
            import matrix_tracker as mt
            qp = float(mt.QP)                           # k = QP·поле — побитово как сборка ядра (edits.strengths)

            def ap(r, v, j=j, cmd=cmd, qp=qp):
                r.push_perturb([(cmd, j, qp * v)])
            out.append(Knob(s, ap, _step(step, s, attr, d0), unit))
        elif area in ("device", "insert"):
            # Вставка (DeviceType) — жёсткое тело из полюсов-диполей: её «поле» — это BSCALE всех её изгибов,
            # как у ондулятора-класса, только без зазора (зазор → множитель поля делает lt.GapLaw, а в ручку
            # идёт уже множитель). Имя — экземпляр из манифеста мест (U01I), адрес на доске — <экземпляр>.field.
            if attr != "field":
                raise ValueError(f"{s}: ручка вставки — device.<экземпляр>.field (множитель поля её изгибов)")
            bends_map = getattr(ring, "device_bends", None)
            if not bends_map:
                raise ValueError(f"{s}: у кольца нет описи вставок — стройте его через Facility.ring(...), "
                                 f"тогда device.<экземпляр>.field работает")
            if obj not in bends_map:
                raise ValueError(f"{s}: нет вставки {obj!r} (есть: {', '.join(sorted(bends_map)[:6]) or 'нет'})")
            bends = [int(j) for j in bends_map[obj]]
            if not bends:
                raise ValueError(f"{s}: у вставки {obj!r} нет изгибов — поле масштабировать нечего")
            base = {j: sv.get(("BSCALE", j), 1.0) for j in bends}
            nm = f"device.{obj}.field"
            ap = (lambda r, v, bends=bends, base=base:
                  r.push_perturb([("BSCALE", j, base[j] + v) for j in bends]))
            out.append(Knob(nm, ap, _step(step, nm, "field", 1e-3), "отн."))
        else:
            raise ValueError(f"ручка {s!r}: область {area!r} не поддержана (element, rf, beam.delta, undulator, "
                             f"device, design)")


# ============================================================================== наблюдаемые
class Ctx:
    """Контекст одной оценки: кольцо в нужном состоянии, импульс δ, размерность орбиты, тёплый старт орбиты.
    Тяжёлые величины (орбита, матрицы переноса, Твисс, хроматизм, ADTS, связь, RDT, излучение) — лениво, общие
    для всех наблюдаемых оценки."""

    def __init__(self, ring, delta=0.0, dims=4, co0=None, opts=None):
        self.ring = ring
        self.delta = float(delta)
        self.dims = int(dims)
        self._co0 = co0
        self.opts = dict(opts or {})
        self._c: Dict[str, Any] = {}

    def _get(self, key, fn):
        if key not in self._c:
            self._c[key] = fn()
        return self._c[key]

    @property
    def co(self):
        """Замкнутая орбита (6 компонент): dims=4 — поперечная при δ; dims=6 — 6D-равновесие с ВЧ и СИ."""
        def f():
            import ring_analysis as ra
            co = np.asarray(ra.closed_orbit(self.ring, delta=self.delta, dims=self.dims, z0=self._co0), float)
            if not np.all(np.isfinite(co)):
                raise RuntimeError("замкнутой орбиты нет (машина неустойчива)")
            return co
        return self._get("co", f)

    @property
    def orbit(self):
        """Состояния на замкнутой орбите в строках track_elements: (n_mag + 1, 6)."""
        return self._get("orbit", lambda: np.asarray(self.ring.track_elements([self.co])[0], float))

    @property
    def traj_start(self):
        """Начальное состояние траектории первого прохода у плоскости: opts["trajectory_start"] или нули (δ оценки)."""
        s = np.zeros(6) if self.opts.get("trajectory_start") is None else np.asarray(self.opts["trajectory_start"], float)
        s = np.array(s, float); s[5] = s[5] + self.delta
        return s

    @property
    def trajectory(self):
        """Траектория ОДНОГО прохода от traj_start (без замыкания) в строках track_elements: (n_mag + 1, 6)."""
        return self._get("traj", lambda: np.asarray(self.ring.track_elements([self.traj_start])[0], float))

    @property
    def R_traj(self):
        """Матрицы переноса вдоль траектории первого прохода (для аналитического причинного отклика)."""
        def f():
            import ring_analysis as ra
            _, R, tr = ra.transfer_matrices(self.ring, self.delta, orbit=self.traj_start)
            self._c.setdefault("traj", np.asarray(tr, float))
            return R
        return self._get("R_traj", f)

    @property
    def R(self):
        """Матрицы переноса от плоскости до выходов элементов вокруг орбиты: (n_mag + 1, 6, 6)."""
        def f():
            import ring_analysis as ra
            _, R, orb = ra.transfer_matrices(self.ring, self.delta, orbit=self.co)
            self._c.setdefault("orbit", np.asarray(orb, float))
            return R
        return self._get("R", f)

    @property
    def twiss(self):
        """β, α, ψ, η (несвязанные блоки), ν (полные), alphac — ra.twiss_from_matrices."""
        def f():
            import ring_analysis as ra
            return ra.optics_from_matrices(self.ring, self.R)          # линия — от ring.twiss0
        return self._get("twiss", f)

    def _no_rf(self, what):
        if self.ring.rf:
            raise ValueError(f"{what}: считается на кольце без ВЧ (ν(δ) и пооборотные частоты при постоянном δ)")
        if getattr(self.ring, "isr", False):
            raise ValueError(f"{what}: кольцо в квантовом режиме излучения — трек стохастичен")

    def chroma(self):
        """(ξx, ξy) = dν/dδ: частоты по матрицам оборота на орбитах δ ± h, ± 2h, схема 4-го порядка."""
        def f():
            import ring_analysis as ra
            self._no_rf("хроматизм")
            h = float(self.opts.get("chroma_step", 1e-3))
            nus = {}
            for m in (-2, -1, 1, 2):
                d = self.delta + m * h
                co = ra.closed_orbit(self.ring, delta=d, z0=self.co)
                _, M = ra.one_turn_matrix(self.ring, d, orbit=co)
                nus[m] = np.array(ra.tunes_from_matrix(M), float)
            ref = nus[1]
            for m in nus:                                     # дробные частоты — развёртка около ν(δ + h)
                nus[m] = ref + ((nus[m] - ref + 0.5) % 1.0 - 0.5)
            return (-nus[2] + 8.0 * nus[1] - 8.0 * nus[-1] + nus[-2]) / (12.0 * h)
        return self._get("chroma", f)

    def adts(self):
        """dν/dJ трекингом: малые амплитуды от орбиты (по x до adts_amp, по y — половина), adts_turns оборотов,
        частоты и действия — NAFF (spectral.spectrum), наклон — квадратичной подгонкой (как kickmap_check).
        Вторая плоскость каждой группы — постоянная затравка 10 % амплитуды: при 10⁻⁶ м её частоту в спектре
        забивали комбинационные линии первой плоскости (dνx/dJy врал в полтора раза); постоянное J второй
        плоскости сдвигает только ν0 группы, а не наклон."""
        def f():
            from synchrotronsim import spectral as sp
            self._no_rf("ADTS")
            tw, co = self.twiss, self.co
            beta = (float(tw["betax"][-1]), float(tw["betay"][-1]))
            alpha = (float(tw["alphax"][-1]), float(tw["alphay"][-1]))
            n = int(self.opts.get("adts_turns", 512))
            ax = float(self.opts.get("adts_amp", 2e-4))
            amps = np.array([0.25, 0.5, 0.75, 1.0])
            st = [co + np.array([a * ax, 0, 0.05 * ax, 0, 0, 0]) for a in amps] + \
                 [co + np.array([0.1 * ax, 0, a * ax * 0.5, 0, 0, 0]) for a in amps]
            T = self.ring.track_tbt(np.array(st), n)
            q = [sp.spectrum(T[i][:n], beta, alpha, orbit=co) for i in range(len(st))]
            out = {}
            for pl, grp in (("x", q[:len(amps)]), ("y", q[len(amps):])):
                J = np.array([g["J" + pl] for g in grp])
                for nu in ("x", "y"):
                    out[f"adts_{nu}{pl}"] = float(np.polyfit(J, [g["nu" + nu] for g in grp], 2)[1])
            return out
        return self._get("adts", f)

    def coupled(self):
        def f():
            from synchrotronsim import coupling as cp
            return cp.coupled_optics(self.ring, orbit=self.co, R=self.R, et=False)
        return self._get("coupled", f)

    def node_optics(self):
        def f():
            from synchrotronsim import rdt
            return rdt.node_optics(self.ring, nodes=int(self.opts.get("rdt_nodes", 4)), R=self.R, orbit=self.co)
        return self._get("nodes", f)

    def rdt(self, names, at=None):
        from synchrotronsim import rdt
        return rdt.driving_terms(self.ring, names=list(names), opt=self.node_optics(), at=at)

    def rad(self):
        def f():
            import ring_matrix as rm
            return dict(rm.radiation_integrals(self.ring))
        return self._get("rad", f)

    def emit(self):
        def f():
            from synchrotronsim import coupling as cp
            r = self.ring
            if not getattr(r, "sr", False) or getattr(r, "isr", False) or not r.rf or self.dims != 6:
                raise ValueError("beam.emit_*: нужно кольцо radiation='mean' с ВЧ и dims=6")
            return np.asarray(cp.eigen_emittances(r, self.co), float)
        return self._get("emit", f)


def _obs_rows(idx, sel):
    if sel:
        rows, _ = idx.select(sel, rows=True)
        return np.asarray(rows, int)
    return idx.monitors()


def expand_observables(ring, observables, idx=None):
    """Наблюдаемые как объекты Observable (строки и подписи — по селекторам)."""
    if isinstance(observables, (str, Observable)):
        observables = [observables]
    idx = idx or Index(ring)
    out = []
    for spec in observables:
        if isinstance(spec, Observable):
            out.append(spec)
            continue
        if not isinstance(spec, str):
            raise TypeError(f"наблюдаемая {spec!r}: строка-адрес или Observable")
        start = len(out)
        _obs_from_addr(spec.strip(), idx, out)
        for o in out[start:]:
            o.builtin = True
    names = [o.name for o in out]
    dup = {n for n in names if names.count(n) > 1}
    if dup:
        raise ValueError(f"наблюдаемые повторяются: {sorted(dup)[:3]}")
    return out


RAD_KEYS = ("I1", "I2", "I3", "I4", "I5", "I4y", "I5y", "U0", "Jx", "Jy", "Js", "taux", "tauy", "taudelta", "ex0", "ey0",
            "Sdelta0",
            "alphac", "Qs", "phi_s", "Sz0")


def _obs_from_addr(s, idx, out):
    """Наблюдаемая по адресу s — в список out."""
    if True:
        body, _, sel = s.partition("@")
        area, _, attr = body.partition(".")
        if area == "obs":
            if attr not in ("ebpm.x", "ebpm.y"):
                raise ValueError(f"{s}: из obs.* поддержаны obs.ebpm.x и obs.ebpm.y (прочие — orbit.*, optics.*)")
            if sel:                                          # obs.ebpm.* — всегда все BPM; по месту — orbit.x@<сел>
                raise ValueError(f"{s}: у obs.ebpm.* селектора нет (все BPM, как у контуров) — "
                                 f"орбита по месту: orbit.{attr[-1]}@{sel}")
            r = idx.monitors(); c = 0 if attr.endswith("x") else 2
            out.append(Observable(s, (lambda ctx, r=r, c=c: ctx.orbit[r, c]), "м", idx.labels(r), orbit=(r, c)))
        elif area == "orbit":
            if attr not in _ORBIT:
                raise ValueError(f"{s}: компонента орбиты — {', '.join(_ORBIT)}")
            c, unit = _ORBIT[attr]
            r = _obs_rows(idx, sel)
            out.append(Observable(s, (lambda ctx, r=r, c=c: ctx.orbit[r, c]), unit, idx.labels(r),
                                  orbit=(r, c) if c < 4 else None))
        elif area == "trajectory":
            if attr not in _ORBIT:
                raise ValueError(f"{s}: компонента траектории — {', '.join(_ORBIT)}")
            c, unit = _ORBIT[attr]
            r = _obs_rows(idx, sel)
            out.append(Observable(s, (lambda ctx, r=r, c=c: ctx.trajectory[r, c]), unit, idx.labels(r),
                                  traj=(r, c) if c < 4 else None))
        elif area == "optics":
            if attr in _TWISS:
                key, unit = _TWISS[attr]
                r = _obs_rows(idx, sel)
                k = 1.0 / (2.0 * math.pi) if key.startswith("psi") else 1.0
                out.append(Observable(s, (lambda ctx, r=r, key=key, k=k: np.asarray(ctx.twiss[key])[r] * k), unit,
                                      idx.labels(r)))
            elif attr in ("nux", "nuy", "alphac"):
                out.append(Observable(s, (lambda ctx, a=attr: np.array([float(ctx.twiss[a])])), ""))
            elif attr in ("xi_x", "xi_y"):
                i = 0 if attr == "xi_x" else 1
                out.append(Observable(s, (lambda ctx, i=i: ctx.chroma()[i:i + 1]), ""))
            elif attr in _ADTS:
                out.append(Observable(s, (lambda ctx, a=attr: np.array([ctx.adts()[a]])), "1/м"))
            else:
                raise ValueError(f"{s}: оптика — {', '.join(list(_TWISS) + ['nux', 'nuy', 'alphac', 'xi_x', 'xi_y'] + list(_ADTS))}")
        elif area == "coupling":
            if attr in ("f1001", "f1010"):
                r = _obs_rows(idx, sel)
                out.append(Observable(s, (lambda ctx, r=r, a=attr: np.asarray(ctx.coupled()[a])[r]), "", idx.labels(r)))
            elif attr == "cminus":
                def fn(ctx):
                    from synchrotronsim import coupling as cp
                    return np.array([cp.closest_tune_approach(ctx.ring, opt=ctx.node_optics())["cminus"]])
                out.append(Observable(s, fn, ""))
            else:
                raise ValueError(f"{s}: связь — coupling.f1001 | f1010 [@сел] | cminus")
        elif area == "rdt":
            from synchrotronsim import rdt
            if not attr or attr[0] not in "hf" or ("h" + attr[1:]) not in rdt.TERMS:
                raise ValueError(f"{s}: член RDT — h/f + один из {', '.join(rdt.TERMS)}")
            hn = "h" + attr[1:]
            j_, k_, l_, m_, _p = rdt.TERMS[hn]
            if attr[0] == "f" and j_ == k_ and l_ == m_:
                raise ValueError(f"{s}: у хроматического/детюнингового члена f не определён — берите {hn}")
            if attr[0] == "h":
                if sel:
                    raise ValueError(f"{s}: h — у плоскости наблюдения; по месту — f{attr[1:]}@<сел>")
                out.append(Observable(s, (lambda ctx, hn=hn: np.array([ctx.rdt([hn])["h"][hn]])), ""))
            elif sel:
                r = _obs_rows(idx, sel)
                out.append(Observable(s, (lambda ctx, hn=hn, r=r: np.asarray(ctx.rdt([hn], at=r)["f_at"][hn])), "",
                                      idx.labels(r)))
            else:
                out.append(Observable(s, (lambda ctx, hn=hn: np.array([ctx.rdt([hn])["f"][hn]])), ""))
        elif area == "rad":
            if attr not in RAD_KEYS:
                raise ValueError(f"{s}: интегралы излучения — rad.{' | '.join(RAD_KEYS)} (Qs, phi_s, Sz0 — кольцо с ВЧ)")
            unit = _RAD_UNITS.get(attr, "")
            out.append(Observable(s, (lambda ctx, a=attr: np.array([float(ctx.rad()[a])])), unit))
        elif area == "beam":
            m = {"emit_x": 0, "emit_y": 1, "emit_z": 2}
            if attr not in m:
                raise ValueError(f"{s}: пучок — beam.emit_x | emit_y | emit_z")
            out.append(Observable(s, (lambda ctx, i=m[attr]: ctx.emit()[i:i + 1]), "м·рад"))
        else:
            raise ValueError(f"наблюдаемая {s!r}: область {area!r} не поддержана "
                             f"(orbit, obs, optics, coupling, rdt, rad, beam)")


# ============================================================================== результат
@dataclass
class Response:
    """Матрица отклика: строки — наблюдаемые (блоками), столбцы — ручки. matrix[i, j] = ∂(строка i)/∂(ручка j)."""
    matrix: np.ndarray
    rows: List[str]
    cols: List[str]
    blocks: Dict[str, slice]
    row_units: List[str]
    col_units: List[str]
    base: np.ndarray
    steps: np.ndarray
    method: str
    around: str
    nonlinearity: Optional[np.ndarray] = None   # (блоки × ручки): квадратичная часть / линейная на шаге
    info: Dict[str, Any] = field(default_factory=dict)

    def nonlinear(self, observable):
        """Нелинейность ручек для блока observable (массив по столбцам) или None."""
        if self.nonlinearity is None:
            return None
        return self.nonlinearity[list(self.blocks).index(observable)]

    @property
    def shape(self):
        return self.matrix.shape

    def block(self, observable, knobs=None):
        """Строки одной наблюдаемой (и, если задано, только столбцы knobs — имена или индексы)."""
        sl = self.blocks[observable]
        R = self.matrix[sl]
        if knobs is None:
            return R
        cols = [self.cols.index(k) if isinstance(k, str) else int(k) for k in knobs]
        return R[:, cols]

    def pinv(self, rcond=1e-3, rows=None):
        """Псевдообратная (SVD с отсечкой rcond от наибольшего сингулярного числа); rows — имя блока или срез."""
        R = self.matrix if rows is None else (self.block(rows) if isinstance(rows, str) else self.matrix[rows])
        return np.linalg.pinv(R, rcond=rcond)

    def solve(self, target, rcond=1e-3, rows=None):
        """Изменения ручек u, при которых линейный отклик R·u ближе всего к target (МНК с отсечкой rcond).
        Коррекция к нулю — target = −base."""
        return self.pinv(rcond, rows) @ np.asarray(target, float)

    def singular_values(self, rows=None):
        R = self.matrix if rows is None else (self.block(rows) if isinstance(rows, str) else self.matrix[rows])
        return np.linalg.svd(R, compute_uv=False)

    def to_csv(self, path, excel=True):
        """Матрица в CSV: первая строка — ручки, далее строка на наблюдаемую. excel=True — «;» и десятичная запятая
        (для людей), иначе «,» и точка."""
        sep, dec = (";", ",") if excel else (",", ".")
        fmt = lambda v: repr(float(v)).replace(".", dec) if excel else repr(float(v))
        with open(path, "w", encoding="utf-8-sig" if excel else "utf-8", newline="") as f:
            f.write(sep.join(["наблюдаемая", "единицы"] + [f"{c} [{u}]" if u else c
                                                           for c, u in zip(self.cols, self.col_units)]) + "\n")
            for i, (r, u) in enumerate(zip(self.rows, self.row_units)):
                f.write(sep.join([r, u] + [fmt(v) for v in self.matrix[i]]) + "\n")
        return path

    def save(self, path):
        with open(path, "wb") as f:
            pickle.dump(self, f)
        return path

    @staticmethod
    def load(path):
        with open(path, "rb") as f:
            return pickle.load(f)

    def __repr__(self):
        return (f"Response({self.matrix.shape[0]}×{self.matrix.shape[1]}, method={self.method}, around={self.around}, "
                f"блоки: {', '.join(self.blocks)}; {self.info.get('seconds', 0):.1f} с)")


# ============================================================================== вычисление
def _flatten(vals):
    """Значения наблюдаемых → один вещественный вектор (комплексные — сначала Re, затем Im)."""
    parts = []
    for v in vals:
        a = np.atleast_1d(np.asarray(v))
        if np.iscomplexobj(a):
            parts += [a.real.astype(float).ravel(), a.imag.astype(float).ravel()]
        else:
            parts.append(a.astype(float).ravel())
    return np.concatenate(parts) if parts else np.zeros(0)


def _layout(O, vals):
    rows, units, blocks = [], [], {}
    i = 0
    for o, v in zip(O, vals):
        a = np.atleast_1d(np.asarray(v))
        n = a.size
        labs = list(o.labels) if o.labels is not None and len(o.labels) == n else (
            [""] if n == 1 else [f"[{k}]" for k in range(n)])
        names = [o.name if lb == "" else (f"{o.name.partition('@')[0]}@{lb}" if not lb.startswith("[") else
                                          f"{o.name}{lb}") for lb in labs]
        if np.iscomplexobj(a):
            names = [f"{nm}:re" for nm in names] + [f"{nm}:im" for nm in names]
            n *= 2
        rows += names
        units += [o.unit] * n
        blocks[o.name] = slice(i, i + n)
        i += n
    return rows, units, blocks


def _workers(ring, n_tasks, workers):
    if workers is not None:
        return max(1, min(int(workers), n_tasks))
    env = os.environ.get("SS_RESP_WORKERS", "").strip()
    if env:
        return max(1, min(int(env), n_tasks))
    if getattr(ring, "backend", None) != "ext":
        return 1
    try:
        import synchrotronsim
        nt = int(synchrotronsim._engine.omp_threads())
    except Exception:
        return 1
    return max(1, min(max(1, nt // 2), n_tasks))


def _offsets(method, check):
    if method == "fd":
        return (1.0, 2.0) if check else (1.0,)
    if method == "fd4":
        return (1.0, -1.0, 2.0, -2.0)
    return (1.0, -1.0)                                         # central (и FD-часть analytic)


def _analytic_orbit(ctx, knob, O):
    """Отклик наблюдаемых-орбит на кик элементов без поля по матрицам переноса (как loco.orm): кик θ в центре
    элемента k даёт на его выходе (L/2·θ, θ); замкнутая орбита z_k = (I − O_k)⁻¹·u, O_k — оборот с выхода k."""
    plane, elems = knob.kick
    out = {}
    if any(o.orbit is not None for o in O):                # замкнутая орбита — только если она нужна
        R = np.asarray(ctx.R, float)
        T = R[:, :4, :4]
        M = T[-1]
        I4 = np.eye(4)
    for o in O:
        if o.orbit is None:
            continue
        rows, c = o.orbit
        Z = np.zeros(len(rows))
        Tb = T[np.asarray(rows, int)]
        for k, L in elems:
            Rk = T[k]; Rki = np.linalg.inv(Rk)
            A = np.linalg.inv(I4 - Rk @ M @ Rki)
            u = np.array([0.5 * L, 1.0, 0.0, 0.0]) if plane == "x" else np.array([0.0, 0.0, 0.5 * L, 1.0])
            zk = A @ u
            w = Rki @ zk
            wb = Rki @ (zk - u)
            before = np.asarray(rows, int) < k
            z = np.einsum("bij,j->bi", Tb, w)
            z[before] = np.einsum("bij,j->bi", Tb[before], wb)
            Z += z[:, c]
        out[o.name] = Z
    if any(o.traj is not None for o in O):                 # траектория первого прохода: причинный отклик
        Tt = np.asarray(ctx.R_traj, float)[:, :4, :4]
        for o in O:
            if o.traj is None:
                continue
            rows, c = o.traj
            rows = np.asarray(rows, int)
            Z = np.zeros(len(rows))
            for k, L in elems:
                u = np.array([0.5 * L, 1.0, 0.0, 0.0]) if plane == "x" else np.array([0.0, 0.0, 0.5 * L, 1.0])
                w = np.linalg.inv(Tt[k]) @ u                 # кик на выходе k → эквивалент у плоскости
                after = rows >= k
                Z[after] += np.einsum("bij,j->bi", Tt[rows[after]], w)[:, c]
            out[o.name] = Z
    return out


def response(ring, knobs, observables, *, method="central", step=None, around="current", dims=None, delta=0.0,
             workers=None, cache=False, check=False, opts=None, progress=None):
    """Матрица отклика наблюдаемых observables на ручки knobs (см. шапку модуля). Возврат Response.

    ring — ring_cpp.CppRing (или машина / номер решётки — тогда make_ring); step — шаг всех ручек, dict по имени
    ручки или атрибуту, None — по умолчанию для атрибута; dims — 4 (без ВЧ) или 6 (6D-равновесие; по умолчанию 6
    у кольца с ВЧ); delta — импульс оценки (dims=4); check — у "fd" ещё точка 2h для оценки нелинейности;
    opts — параметры оценок (chroma_step, adts_turns, adts_amp, rdt_nodes); progress(done, total) — ход."""
    t0 = time.time()
    if method not in METHODS:
        raise ValueError(f"method: {' | '.join(METHODS)}")
    if around == "design":
        around = "clean"
    if around not in AROUND:
        raise ValueError(f"around: {' | '.join(AROUND)}")
    if not hasattr(ring, "save_state"):
        ring = make_ring(ring)
    dims = int(dims or (6 if ring.rf else 4))
    if dims not in (4, 6):
        raise ValueError("dims: 4 или 6")
    if method == "auto":
        method = "analytic"
    state0 = ring.save_state()
    cav0 = _cav_state(ring)                                    # свои параметры резонаторов (ручки rf.<резонатор>.*)
    base_state = state0 if around == "current" else dict(base=[], transient=[], rf=state0["rf"], mev=state0["mev"])
    try:
        ring.restore_state(base_state)
        idx = Index(ring)
        K = expand_knobs(ring, knobs, step, idx)
        O = expand_observables(ring, observables, idx)
        if dims == 6 and any(k.context == "delta" for k in K):
            raise ValueError("beam.delta — ручка 4D-орбиты (dims=4): при dims=6 импульс задаёт ВЧ")
        # ---- кэш
        path = None
        if cache:
            custom = [k for k in K if not (k.builtin or k.key)] + [o for o in O if not (o.builtin or o.key)]
            if not custom:                                     # своя ручка/наблюдаемая без key — не кэшируется
                key = repr((ring.fingerprint(), [(k.name, k.key, repr(k.step)) for k in K], [(o.name, o.key) for o in O],
                            method, dims, repr(float(delta)), around, bool(check), sorted((opts or {}).items())))
                path = os.path.join(CACHE_DIR, f"resp_{hashlib.md5(key.encode()).hexdigest()[:16]}.pkl")
                if os.path.exists(path):
                    try:
                        res = Response.load(path)
                        res.info = dict(res.info, cached=path)
                        return res
                    except Exception:
                        pass
        # ---- база
        ctx0 = Ctx(ring, delta, dims, None, opts)
        base_vals = [np.asarray(o.fn(ctx0)) for o in O]
        needs_co = any(not (o.traj is not None and o.orbit is None) for o in O) or any(k.context for k in K)
        co0 = np.array(ctx0.co) if needs_co else None    # траектории первого прохода орбита не нужна
        rows, units, blocks = _layout(O, base_vals)
        f0 = _flatten(base_vals)
        need_R = method == "analytic" and dims == 4 and any(k.kick for k in K) and any(
            o.orbit is not None or o.traj is not None for o in O)
        analytic_cols = {}
        if need_R:
            for k in K:
                if k.kick:
                    analytic_cols[k.name] = _analytic_orbit(ctx0, k, O)
        all_orbit = all(o.orbit is not None or o.traj is not None for o in O)
        offs = _offsets(method, check)
        tasks = []                                             # (столбец, ручка, смещения)
        for j, k in enumerate(K):
            if k.name in analytic_cols and all_orbit:
                tasks.append((j, k, ()))
            else:
                tasks.append((j, k, offs))
        # ---- столбцы
        done = [0]
        total = len(tasks)

        def column(r, t):
            j, k, oo = t
            res = {}
            for m in oo:
                r.restore_state(base_state)
                _cav_restore(r, cav0)
                v = m * k.step
                d = delta
                if k.context == "delta":
                    d = delta + v
                elif k.apply is not None:
                    k.apply(r, v)
                c = Ctx(r, d, dims, co0, opts)
                res[m] = _flatten([np.asarray(o.fn(c)) for o in O])
            done[0] += 1
            if progress:
                progress(done[0], total)
            return res

        nw = _workers(ring, len(tasks), workers)
        if nw <= 1:
            outs = [column(ring, t) for t in tasks]
        else:
            outs = _parallel(ring, tasks, column, nw)
        ring.restore_state(base_state)
        _cav_restore(ring, cav0)
        # ---- сборка
        n_rows = f0.size
        Rm = np.zeros((n_rows, len(K)))
        nonlin = np.full((len(blocks), len(K)), np.nan)
        for (j, k, oo), res in zip(tasks, outs):
            h = k.step
            if oo:
                if method == "fd":
                    Rm[:, j] = (res[1.0] - f0) / h
                    if check:
                        nonlin[:, j] = _ratio(res[2.0] - 2.0 * res[1.0] + f0, res[1.0] - f0, blocks)
                elif method == "fd4":
                    Rm[:, j] = (8.0 * (res[1.0] - res[-1.0]) - (res[2.0] - res[-2.0])) / (12.0 * h)
                    cen = (res[1.0] - res[-1.0]) / (2.0 * h)
                    nonlin[:, j] = _ratio((cen - Rm[:, j]) * h, Rm[:, j] * h, blocks)
                else:
                    Rm[:, j] = (res[1.0] - res[-1.0]) / (2.0 * h)
                    nonlin[:, j] = _ratio(res[1.0] + res[-1.0] - 2.0 * f0, res[1.0] - res[-1.0], blocks)
            if k.name in analytic_cols:
                for o in O:
                    if o.name in analytic_cols[k.name]:
                        Rm[blocks[o.name], j] = analytic_cols[k.name][o.name]
        info = dict(seconds=time.time() - t0, workers=nw, dims=dims, delta=float(delta), evaluations=sum(len(t[2]) for t in tasks),
                    analytic=sorted(analytic_cols), fingerprint=ring.fingerprint(),
                    co=None if co0 is None else co0.tolist())
        res = Response(Rm, rows, [k.name for k in K], blocks, units, [k.unit for k in K], f0,
                       np.array([k.step for k in K], float), method, around,
                       None if np.all(np.isnan(nonlin)) else nonlin, info)
        if path:
            os.makedirs(CACHE_DIR, exist_ok=True)
            res.save(path)
        return res
    finally:
        ring.restore_state(state0)
        _cav_restore(ring, cav0)


def _cav_state(ring):
    """Снимок своих параметров резонаторов кольца (CppRing.set_cavity): save_state их не содержит."""
    return dict(getattr(ring, "_cav_over", None) or {})


def _cav_restore(ring, saved):
    """Вернуть свои параметры резонаторов к снимку _cav_state: ручка rf.<резонатор>.volt|phase|harmonic ставит их
    set_cavity, а restore_state их не откатывает (иначе сдвиг остаётся в следующих столбцах и после вызова)."""
    cur = dict(getattr(ring, "_cav_over", None) or {})
    if cur == saved:
        return
    mach = {c.cavity_id: (c.volt_mv, c.phase_deg, c.harmonic) for c in getattr(ring.machine, "cavities", ())}
    for cid, now in cur.items():
        want = saved.get(cid, mach.get(cid))
        if want is not None and tuple(want) != tuple(now):
            ring.set_cavity(cid, *want)                        # None — общий ВЧ кольца
    ring._cav_over = dict(saved)                               # и сам набор — как был (резонатор без своих — без записи)


def _ratio(curv, lin, blocks):
    """Нелинейность столбца по блокам: ‖кривизна‖∞ / ‖линейная часть‖∞ на шаге (у каждого блока свои единицы).
    У блока, где отклик сам на уровне шума оценки, большое значение — шум, а не нелинейность."""
    out = np.full(len(blocks), np.nan)
    for b, sl in enumerate(blocks.values()):
        a = float(np.max(np.abs(lin[sl]))) if lin[sl].size else 0.0
        if a > 0:
            out[b] = float(np.max(np.abs(curv[sl]))) / a
    return out


def _parallel(ring, tasks, fn, nw):
    """Столбцы на nw копиях кольца в потоках (GIL отпущен в ядре), очередью — как control.response.parallel_columns.
    Каждый столбец сам откатывает кольцо к базе — результат не зависит от раздачи (бит-в-бит как последовательно)."""
    import queue
    import threading
    clones = [ring.clone() for _ in range(nw)]
    res = [None] * len(tasks)
    errors = []
    todo = queue.Queue()
    for i in range(len(tasks)):
        todo.put(i)

    def work(w):
        try:
            while not errors:
                try:
                    i = todo.get_nowait()
                except queue.Empty:
                    return
                res[i] = fn(clones[w], tasks[i])
        except Exception as e:
            errors.append(e)

    th = [threading.Thread(target=work, args=(w,), name=f"resp-{w}") for w in range(nw)]
    [t.start() for t in th]
    [t.join() for t in th]
    for c in clones:
        c.close()
    if errors:
        raise errors[0]
    return res


def expand(ring, knobs, step=None):
    """Имена столбцов, которые дадут ручки knobs (с раскрытием [*]) — посмотреть до расчёта."""
    st = ring.save_state()
    try:
        return [k.name for k in expand_knobs(ring, knobs, step)]
    finally:
        ring.restore_state(st)
