# -*- coding: utf-8 -*-
"""Программа опыта: уставки ручек как функции времени (Experiment.program) — медленная раздвижка челюстей
ондулятора, включение контура в момент t, ступенька усиления, рампа напряжения ВЧ…

    exp.program = [
        {"addr": "undulator.und_01.gap", "ramp": [0.0, 2e-3], "from": 6.0, "to": 12.0},    # рампа (уставка привода)
        {"addr": "loop.fofb_x.enabled", "at": 5e-4, "value": 1},                         # ступенька во времени
        {"addr": "loop.fofb_x.gain", "table": [[0, 0.2], [1e-3, 0.5]], "unit": "s"},      # таблица, линейно
        {"addr": "undulator.und_01.slew", "at": 0, "value": 2000.0},                      # скорость привода, мм/с
    ]

Время — модельное (state.t, с); "unit": "turn" — номер оборота plant'а, "step" — шаг планировщика. До начала
записи программа не действует; после конца рампы/таблицы держит последнее значение (одной командой). Команда
подаётся, только когда значение изменилось. Адреса — те, что принимает и кокпит (штатный путь команда → доска):
undulator.<id>.gap | gap_target | slew; loop.<имя>.enabled | gain; cavity.<volt_mv|phase_deg|df_hz>;
act.<aid>.<slew|lag_tau|res|act> (привод актуатора). Значение зазора — уставка: реализованный зазор едет к ней со
скоростью привода (slew), как у живого ондулятора.
"""
from __future__ import annotations

from typing import Any, Dict, List, Optional

UNITS = ("s", "turn", "step")


def _check(e: Dict[str, Any], i: int) -> Dict[str, Any]:
    e = dict(e)
    if not str(e.get("addr") or "").strip():
        raise ValueError(f"программа[{i}]: нет addr")
    forms = [k for k in ("at", "ramp", "table") if k in e]
    if len(forms) != 1:
        raise ValueError(f"программа[{i}] {e['addr']}: ровно одно из at | ramp | table")
    u = e.get("unit", "s")
    if u not in UNITS:
        raise ValueError(f"программа[{i}] {e['addr']}: unit — {', '.join(UNITS)}")
    if "at" in e and "value" not in e:
        raise ValueError(f"программа[{i}] {e['addr']}: at без value")
    if "ramp" in e:
        t0, t1 = (float(x) for x in e["ramp"])
        if not t1 > t0 or "from" not in e or "to" not in e:
            raise ValueError(f"программа[{i}] {e['addr']}: ramp [t0, t1] (t1 > t0), from, to")
    if "table" in e:
        tab = [(float(a), float(b)) for a, b in e["table"]]
        if not tab or any(tab[k + 1][0] <= tab[k][0] for k in range(len(tab) - 1)):
            raise ValueError(f"программа[{i}] {e['addr']}: table [[t, v], …] с возрастающим t")
    return e


def check_program(entries) -> List[Dict[str, Any]]:
    return [_check(e, i) for i, e in enumerate(entries or [])]


def value_at(e: Dict[str, Any], x: float) -> Optional[float]:
    """Значение уставки в момент x (в единицах e["unit"]); None — программа ещё не началась."""
    if "at" in e:
        return float(e["value"]) if x >= float(e["at"]) else None
    if "ramp" in e:
        t0, t1 = (float(v) for v in e["ramp"])
        if x < t0:
            return None
        w = min(1.0, (x - t0) / (t1 - t0))
        return float(e["from"]) + w * (float(e["to"]) - float(e["from"]))
    tab = [(float(a), float(b)) for a, b in e["table"]]
    if x < tab[0][0]:
        return None
    for (ta, va), (tb, vb) in zip(tab, tab[1:]):
        if x <= tb:
            return va + (vb - va) * (x - ta) / (tb - ta)
    return tab[-1][1]


def apply_command(sch, state, plant, addr: str, value) -> None:
    """Команда на адрес — штатный путь кокпита (команда → доска). Неизвестный адрес — ValueError."""
    from . import addresses as A
    addr = A.canonical(addr)
    kind = A.kind_of(addr)
    if kind == "undulator":
        gid, _, attr = addr[len("undulator."):].partition(".")
        u = state.undulators.get(gid)
        if u is None:
            raise ValueError(f"{addr}: нет ондулятора {gid} (есть: {', '.join(state.undulators) or 'нет'})")
        if attr in ("gap", "gap_target"):
            u.command(float(value))
        elif attr == "slew":
            u.slew_mm_s = float(value)
        else:
            raise ValueError(f"{addr}: у ондулятора задаются gap | gap_target | slew")
    elif kind == "loop":
        name, _, fld = addr[len("loop."):].rpartition(".")
        spec = sch.loops.get(name)
        if spec is None:
            raise ValueError(f"{addr}: нет контура {name}")
        if fld == "enabled":
            sch.set_enabled(name, bool(value))
        elif fld == "gain":
            spec.controller.params["gain"] = float(value)
        else:
            raise ValueError(f"{addr}: у контура задаются enabled | gain")
    elif kind == "cavity":
        obj = addr.split(".", 1)[1]
        tp = getattr(plant, "tbt", None) or plant
        if obj not in A.CAVITY_WRITABLE or obj == "n_bunches" or not hasattr(tp, "set_cavity"):
            raise ValueError(f"{addr}: у резонатора задаются volt_mv | phase_deg | df_hz (plant с ВЧ)")
        tp.set_cavity(**{obj: float(value)})
    elif kind == "act":
        p = A.parse(addr)
        if p.attr not in ("slew", "lag_tau", "res", "act"):
            raise ValueError(f"{addr}: у привода задаются slew | lag_tau | res | act")
        state.limits.set(p.obj, **{p.attr: (bool(value) if p.attr == "act" else float(value))})
    else:
        raise ValueError(f"{addr}: программой задаются undulator.*, loop.*, cavity.*, act.<aid>.<привод>")


class Program:
    """Исполнитель программы на шагах планировщика."""

    def __init__(self, entries, sch, state, plant):
        self.entries = check_program(entries)
        self.sch, self.state, self.plant = sch, state, plant
        self.last: Dict[int, float] = {}
        self.log: List[tuple] = []                 # (шаг, время, адрес, значение) — поданные команды

    def tick(self, step: int, turn: int) -> None:
        t = float(self.state.t)
        for i, e in enumerate(self.entries):
            x = {"s": t, "turn": float(turn), "step": float(step)}[e.get("unit", "s")]
            v = value_at(e, x)
            if v is None or self.last.get(i) == v:
                continue
            apply_command(self.sch, self.state, self.plant, e["addr"], v)
            self.last[i] = v
            self.log.append((int(step), t, e["addr"], float(v)))
