# -*- coding: utf-8 -*-
"""Апертуры (вакуумные камеры) элементов кольца — таблица `apertures.csv` и правила выбора, общие с C++
(`matrix_ring.h: readApertures`).

    lattice_id;match;shape;ax_mm;ay_mm;dx_mm;dy_mm;note

match — `inst:<instance_id>` | `<device_type_id>` | `kind:<kind>` | `*` (приоритет в этом порядке); shape —
`ellipse` | `rect` | `blade+x` | `blade-x` | `blade+y` | `blade-y` | `none` (none — снять камеру у этих элементов);
ax, ay — полуоси (может быть inf — без ограничения по оси), dx, dy — смещение центра камеры от опорной орбиты в рамке
элемента (мм). Лезвие скрепера (SCRAPER elegant): blade+x теряет x > ax, blade-x — x < ax, blade+y — y > ay,
blade-y — y < ay (ax/ay — координата края со знаком). Проверка в ядре — на входе и выходе тела каждого элемента (как MAXAMP
elegant). Нет файла или строк решётки ⇒ камер нет (как прежде: потеря только численная или по порогу limit).

Массив для ядра — (n_элементов, 5): shape (0 нет, 1 эллипс, 2 прямоугольник, 3…6 лезвия +x, −x, +y, −y), ax, ay,
dx, dy в метрах."""
import csv
import os

import numpy as np

SHAPES = {"none": 0, "": 0, "ellipse": 1, "rect": 2, "blade+x": 3, "blade-x": 4, "blade+y": 5, "blade-y": 6}


def valid(code, ax, ay):
    """Согласованность камеры (как Aperture::valid ядра): эллипс/прямоугольник — полуоси > 0 (может быть inf),
    лезвие — конечный край."""
    import math
    if code == 0:
        return True
    if code in (1, 2):
        return ax > 0 and ay > 0
    return math.isfinite(ax if code in (3, 4) else ay)
COLUMNS = ("lattice_id", "match", "shape", "ax_mm", "ay_mm", "dx_mm", "dy_mm", "note")
WHERE = {0: "жива", 1: "вход", 2: "выход", 3: "численно", 4: "порог у плоскости"}


def _num(v):
    v = (v or "").strip().replace(",", ".")
    return float(v) if v not in ("", "-") else 0.0


def check_rules(rules, lattice):
    """Проверка правил решётки (как C++ readApertures): непустой match без повторов, известная форма, полуоси > 0
    у ellipse/rect. Возврат rules."""
    seen = set()
    for r in rules:
        if not r.match:
            raise ValueError("apertures.csv: пустой match")
        if r.match in seen:
            raise ValueError(f"apertures.csv: решётка {lattice}, match {r.match} дважды")
        seen.add(r.match)
        if r.shape not in SHAPES:
            raise ValueError(f"apertures.csv: форма {r.shape!r} (допустимо ellipse, rect, blade±x, blade±y, none)")
        if not valid(SHAPES[r.shape], r.ax, r.ay):
            raise ValueError(f"apertures.csv: match {r.match} — полуоси ax_mm, ay_mm > 0 (лезвие — конечный край)")
    return tuple(rules)


def rules_of(machine):
    """Правила камер машины (Machine.apertures) → {match: (shape, ax, ay, dx, dy)} в м."""
    return {r.match: ((SHAPES[r.shape], r.ax, r.ay, r.dx, r.dy) if SHAPES[r.shape] else (0, 0.0, 0.0, 0.0, 0.0))
            for r in getattr(machine, "apertures", ()) or ()}


def read_rows(path, lattice):
    """Строки решётки lattice: {match: (shape, ax, ay, dx, dy) в м}. Нет файла — {}."""
    if not path or not os.path.exists(path):
        return {}
    out = {}
    with open(path, encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f, delimiter=";"):
            if (r.get("lattice_id") or "").strip() != str(int(lattice)):
                continue
            m = (r.get("match") or "").strip()
            if not m:
                raise ValueError("apertures.csv: пустой match")
            if m in out:
                raise ValueError(f"apertures.csv: решётка {lattice}, match {m} дважды")
            sh = (r.get("shape") or "").strip().lower()
            if sh not in SHAPES:
                raise ValueError(f"apertures.csv: форма {sh!r} (допустимо ellipse, rect, blade±x, blade±y, none)")
            code = SHAPES[sh]
            ax, ay, dx, dy = (_num(r.get(k)) * 1e-3 for k in ("ax_mm", "ay_mm", "dx_mm", "dy_mm"))
            if not valid(code, ax, ay):
                raise ValueError(f"apertures.csv: match {m} — полуоси ax_mm, ay_mm > 0 (лезвие — конечный край)")
            out[m] = (code, ax, ay, dx, dy) if code else (0, 0.0, 0.0, 0.0, 0.0)
    return out


def resolve(machine, rows):
    """Камеры элементов машины по строкам read_rows: (n, 5). Приоритет inst > тип устройства > kind > *."""
    E = machine.elements
    n = len(E)
    out = np.zeros((n, 5))
    if not rows:
        return out
    for j in range(n):
        for key in (f"inst:{E.instance_id[j]}", str(E.device_type[j]), f"kind:{E.kind[j]}", "*"):
            a = rows.get(key)
            if a is not None:
                out[j] = a
                break
    return out


def for_machine(machine):
    """Камеры элементов машины по её правилам (Machine.apertures — из таблицы или документа; таблиц не читает)."""
    return resolve(machine, rules_of(machine))


def as_array(apertures, n):
    """Явно заданные камеры → (n, 5) float64 (None/пусто — (0, 5): снять)."""
    if apertures is None:
        return np.zeros((0, 5))
    a = np.ascontiguousarray(np.asarray(apertures, float).reshape(-1, 5))
    if len(a) not in (0, n):
        raise ValueError(f"апертуры: {len(a)} строк, а элементов {n}")
    return a


def losses(raw, s_in, s_out, circumference):
    """Ответ ядра track_loss (n, 11) → dict: final (n, 6; NaN у потерянных), alive, turn, elem, where, x, y и s —
    место потери по опорной орбите (вход/выход элемента, у плоскости — периметр; −1 у живых)."""
    raw = np.asarray(raw, float)
    turn = raw[:, 6].astype(int); elem = raw[:, 7].astype(int); where = raw[:, 8].astype(int)
    s_in = np.asarray(s_in, float); s_out = np.asarray(s_out, float); n = len(s_in)
    s = np.full(len(raw), -1.0)
    for i, (e, w) in enumerate(zip(elem, where)):
        if w == 0:
            continue
        s[i] = float(circumference) if e >= n or e < 0 else (s_out[e] if w == 2 else s_in[e])
    return dict(final=raw[:, :6], alive=where == 0, turn=turn, elem=elem, where=where, x=raw[:, 9], y=raw[:, 10], s=s)
