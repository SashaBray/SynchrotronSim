# -*- coding: utf-8 -*-
"""Многообмоточный корректор как источник ВСЕХ компонент поля: токи обмоток → нормальные и скью-мультиполи.

Корректор СИЛА — пять обмоток на одном ярме (`main`, `c1…c4`; строки `lattice_configs` с одинаковыми x, y, z).
`main` даёт почти чистый горизонтальный кик, `c1…c4` — каждый вертикальный и горизонтальный диполь, нормальный и
скью-квадруполь, секступоль… Связь «токи → поле» в рабочей области (≤ 2,5 А на катушку) линейна — таблица
`linear_coupling.csv` (интеграл момента на ампер-виток по картам, `linear_coupling.py`), витки — `hardware_library`.

Здесь эта связь переводится на язык ядра — мультиполи MAD-X (`docs/MANUAL.md` §3):

    поле обмотки w (единицы mat_*):  Fₛ = Σ_w Kₛ,w · I_w · витки_w / L_eff        s ∈ {B, Bv, G, Gv, S, Sv, O, Ov}
    нормальные:  mat_B = B, mat_G = G, mat_S = S, mat_O = O        (знаки — как у mat_*: mat_B = −B_y)
    скью:        mat_Bs = −Bv, mat_Gs = Gv, mat_Ss = Sv, mat_Os = Ov

Скью-выходы `linear_coupling` — вещественная часть гармоники карты (B_гор + i·B_верт на окружности) со знаком
`MAT_SIGN` (−1 у диполя): Bv = −B_x, отсюда mat_Bs = +B_x = −Bv (Jₙ = QP·mat_sₙ — физическое ∂ⁿB_x/∂xⁿ при
оси карты y = +x кольца). Октуполь (O/Ov) войдёт сам, как только `linear_coupling` будет подогнан и по 4-й
гармонике (нужны карты `workspace/fields_bin`); пока его строк в таблице нет — компонента нулевая.

    from synchrotronsim import corrector as cr
    model = cr.CorrectorModel.load()                     # из БД
    model.fields({"main": 1.0, "c1": 0.5})               # {(n, skew): поле в единицах mat_*}
    model.currents({(0, False): 1e-4, (0, True): 0.0, (1, True): 0.0})   # токи под цели (МНК)
    m2 = cr.with_currents(machine, {j: {"c1": 0.3}})     # Machine с полями токов (таблица мультиполей)
    k = ring.knob("element.#120.I_c1")                   # живая ручка тока обмотки (Δ, А) — все компоненты сразу
"""
from __future__ import annotations

import dataclasses
import math
import re
from typing import Dict, Optional, Sequence, Tuple

import numpy as np

# символ linear_coupling → (порядок n MAD-X, скью?, множитель перевода в mat_*)
SYMBOLS = {"B": (0, False, 1.0), "Bv": (0, True, -1.0), "G": (1, False, 1.0), "Gv": (1, True, 1.0),
           "S": (2, False, 1.0), "Sv": (2, True, 1.0), "O": (3, False, 1.0), "Ov": (3, True, 1.0)}
_WINDING = re.compile(r"_(main|c\d+|I\d+)_")


def winding_of(device_type: str) -> Optional[str]:
    """Имя обмотки по типу устройства (corrector_c1_100A_L100 → c1); не многообмоточный — None."""
    m = _WINDING.search(str(device_type))
    return m.group(1) if m else None


@dataclasses.dataclass
class CorrectorModel:
    """Линейная модель «токи обмоток → поле». per_amp_turn[s][w] — интеграл компоненты s на ампер-виток
    обмотки w; turns[w] — витки на катушку; range_a — верх рабочей области, А на катушку."""
    element: str
    per_amp_turn: Dict[str, Dict[str, float]]
    turns: Dict[str, float]
    range_a: float = 2.5

    @classmethod
    def load(cls, element: str = "corrector", repo=None) -> "CorrectorModel":
        """Из таблиц БД: linear_coupling (матрица) и hardware_library (витки обмоток `<element>_<w>_…`)."""
        from . import db
        repo = repo or db.open_db()
        t = repo.table("linear_coupling")
        K: Dict[str, Dict[str, float]] = {}
        rng = 2.5
        for r in t.rows:
            if t.cell(r, "element") != element:
                continue
            K.setdefault(t.cell(r, "output"), {})[t.cell(r, "winding")] = float(t.cell(r, "per_amp_turn"))
            if t.cell(r, "range_a"):
                rng = float(t.cell(r, "range_a"))
        if not K:
            raise ValueError(f"в linear_coupling нет матрицы для {element} — запустите linear_coupling.py {element}")
        bad = [s for s in K if s not in SYMBOLS]
        if bad:
            raise ValueError(f"linear_coupling: незнакомые выходы {bad} (известны {', '.join(SYMBOLS)})")
        hw = repo.table("hardware_library")
        turns: Dict[str, float] = {}
        for r in hw.rows:
            d = hw.cell(r, "device_type_id")
            w = winding_of(d)
            if d.startswith(element + "_") and w and (hw.cell(r, "turns_per_coil") or "").strip():
                turns.setdefault(w, float(hw.cell(r, "turns_per_coil")))
        windings = sorted({w for row in K.values() for w in row})
        lost = [w for w in windings if w not in turns]
        if lost:
            raise ValueError(f"hardware_library: нет витков обмоток {lost} у {element}")
        return cls(element, K, {w: turns[w] for w in windings}, rng)

    @property
    def windings(self) -> Tuple[str, ...]:
        return tuple(sorted(self.turns))

    @property
    def components(self) -> Tuple[Tuple[int, bool], ...]:
        """Компоненты, которые даёт модель: (n, skew) по выходам таблицы."""
        return tuple(sorted({SYMBOLS[s][:2] for s in self.per_amp_turn}))

    def matrix(self, leff: float):
        """Матрица A (компоненты × обмотки): поле в единицах mat_* на ампер. Строки — self.components."""
        comps = self.components
        A = np.zeros((len(comps), len(self.windings)))
        for s, row in self.per_amp_turn.items():
            n, sk, sg = SYMBOLS[s]
            i = comps.index((n, sk))
            for k, w in enumerate(self.windings):
                A[i, k] += sg * row.get(w, 0.0) * self.turns[w] / float(leff)
        return A

    def fields(self, currents: Dict[str, float], leff: float = 0.1) -> Dict[Tuple[int, bool], float]:
        """Токи обмоток, А → поле по компонентам {(n, skew): единицы mat_*} при длине leff."""
        bad = [w for w in currents if w not in self.turns]
        if bad:
            raise ValueError(f"обмотки {bad} у {self.element} нет (есть {', '.join(self.windings)})")
        I = np.array([float(currents.get(w, 0.0)) for w in self.windings])
        return dict(zip(self.components, self.matrix(leff) @ I))

    def winding_fields(self, winding: str, current: float, leff: float = 0.1) -> Dict[Tuple[int, bool], float]:
        """Поле одной обмотки (для строк её instance_id)."""
        return self.fields({winding: current}, leff)

    def currents(self, targets: Dict[Tuple[int, bool], float], fixed: Optional[Dict[str, float]] = None,
                 leff: float = 0.1, weights: Optional[Dict[Tuple[int, bool], float]] = None,
                 r_ref: float = 0.01) -> Dict[str, float]:
        """Токи под целевые компоненты {(n, skew): поле mat_*} МНК (недоопределено — решение наименьшей нормы).
        fixed — закреплённые токи. Невязки сравниваются ПОЛЕМ НА ОПОРНОМ РАДИУСЕ r_ref (вес rⁿ/n! — вклад
        компоненты n в поле на радиусе r_ref, м); weights — свои веса вместо этих. Компоненты, которых нет в
        targets, не ограничены (закрепить компоненту нулём — передать её в targets со значением 0)."""
        fixed = dict(fixed or {})
        comps = self.components
        A = self.matrix(leff)
        free = [k for k, w in enumerate(self.windings) if w not in fixed]
        If = np.array([float(fixed.get(w, 0.0)) for w in self.windings])
        rows, b, wt = [], [], []
        for c, v in targets.items():
            if c not in comps:
                raise ValueError(f"компоненту {c} модель {self.element} не даёт (есть {comps})")
            i = comps.index(c)
            rows.append(A[i, free]); b.append(float(v) - float(A[i] @ If))
            wt.append(float((weights or {}).get(c, r_ref ** c[0] / math.factorial(c[0]))))
        W = np.array(wt)
        x = np.linalg.lstsq(np.array(rows) * W[:, None], np.array(b) * W, rcond=None)[0]
        out = dict(fixed)
        out.update({self.windings[k]: float(x[i]) for i, k in enumerate(free)})
        return {w: out.get(w, 0.0) for w in self.windings}

    def check_range(self, currents: Dict[str, float]):
        """Обмотки вне рабочей области линейной модели (|I| > range_a) — список (w, I)."""
        return [(w, float(v)) for w, v in currents.items() if abs(float(v)) > self.range_a + 1e-12]


def corrector_windings(machine, j: int, element: str = "corrector") -> Dict[str, int]:
    """Обмотки магнита j: {имя обмотки: строка InstanceTable} — только типы `<element>_<обмотка>_…` (у DQ обмотки
    I1…I3 — другой прибор со своей моделью насыщения). Не многообмоточный корректор — {}."""
    out = {}
    sl = machine.elements.members(int(j))
    for k in range(sl.start, sl.stop):
        d = str(machine.instances.device_type[k])
        w = winding_of(d) if d.startswith(element + "_") else None
        if w:
            out[w] = k
    return out


def winding_table(machine, currents: Dict[int, Dict[str, float]], model: Optional[CorrectorModel] = None):
    """Строки мультиполей обмоток (instance_id, n, normal, skew) для токов {магнит j: {обмотка: А}} —
    каждая обмотка пишет СВОЁ поле в свою строку (как столбцы mat_*/mat_*s обмоток в lattice_configs)."""
    model = model or CorrectorModel.load()
    out = []
    for j, cur in currents.items():
        wins = corrector_windings(machine, j)
        if not wins:
            raise ValueError(f"магнит #{j} ({machine.elements.device_type[j]}) — не многообмоточный корректор")
        leff = float(machine.elements.eff_length[j])
        for w, I in cur.items():
            if w not in wins:
                raise ValueError(f"у магнита #{j} нет обмотки {w} (есть {', '.join(sorted(wins))})")
            f = model.winding_fields(w, float(I), leff)
            iid = str(machine.instances.instance_id[wins[w]])
            for n in sorted({c[0] for c in f}):
                a, b = f.get((n, False), 0.0), f.get((n, True), 0.0)
                if a or b:
                    out.append((iid, n, a, b))
    return out


def with_currents(machine, currents: Dict[int, Dict[str, float]], model: Optional[CorrectorModel] = None):
    """Machine с полями токов корректоров (поверх прежних мультиполей: строки добавляются в Machine.multipoles).
    Токи — {индекс магнита j: {обмотка: А}}. Возврат — новая Machine (отпечаток пересчитан)."""
    from .model import MultipoleTable
    rows = winding_table(machine, currents, model)
    old = machine.multipoles
    ids = list(old.instance_id) if old is not None else []
    ords = list(old.order) if old is not None else []
    nn = list(old.normal) if old is not None else []
    ss = list(old.skew) if old is not None else []
    # порядок строк — порядок обхода обмоток (как у сборки из таблиц), прежние строки обмотки — первыми
    pos = {str(i): k for k, i in enumerate(machine.instances.instance_id)}
    allr = sorted([(pos[str(i)], 0, k, (str(i), int(n), float(a), float(b)))
                   for k, (i, n, a, b) in enumerate(zip(ids, ords, nn, ss))]
                  + [(pos[r[0]], 1, k, r) for k, r in enumerate(rows)])
    tab = MultipoleTable(instance_id=np.array([r[3][0] for r in allr], dtype=object),
                         order=np.array([r[3][1] for r in allr], dtype=np.int64),
                         normal=np.array([r[3][2] for r in allr], float), skew=np.array([r[3][3] for r in allr], float))
    return dataclasses.replace(machine, multipoles=tab, fingerprint="")


def commands(model: CorrectorModel, j: int, dcurrents: Dict[str, float], leff: float, qp: float):
    """Команды ядра (DMN<n>/DMS<n>, j, Δ) для приращений токов обмоток магнита j — все компоненты сразу.
    qp — matrix_tracker.QP: Kₙ = QP·поле (n ≥ 1), K₀ = −QP·поле (как mat_B), Jₙ = QP·поле."""
    from ring_cpp import mp_command
    out = []
    for (n, sk), v in model.fields(dcurrents, leff).items():
        if v == 0.0:
            continue
        out.append((mp_command(n, sk), int(j), (-qp * v) if (n == 0 and not sk) else qp * v))
    return out
