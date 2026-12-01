# -*- coding: utf-8 -*-
"""Ошибки установки и ввод в строй на ЛЮБОЙ машине (БД, конструктор, документ) — без таблиц допусков и имён СИЛА.

    from synchrotronsim import commissioning as cm
    tol = {"quad": dict(dx=30e-6, dy=30e-6, droll=100e-6, field=5e-4),
           "dipole": dict(dx=50e-6, dy=50e-6, field=1e-3), "*": dict(dx=20e-6, dy=20e-6)}
    ideal = cm.ring(machine, nsl=8)                     # кольцо ядра (идеальная машина)
    resp = cm.orbit_response(ideal)                     # отклик орбиты и траектории на корректоры (kind=kicker) в BPM
    v = cm.random_errors(machine, tol, seed=1)          # одна случайная машина (MachineVariant)
    r = v.on(ideal)                                     # копия кольца с этими ошибками
    res = cm.correct_orbit(r, resp)                     # протяжка (если орбиты нет) + SVD по замкнутой орбите
    res["rms_before"], res["rms_after"], res["threaded"]
    rows = cm.ensemble(machine, tol, seeds=range(20))   # ансамбль: доля машин с орбитой, СКО до/после, углы корректоров
    rows = cm.ensemble(machine, tol, seeds=range(20), task=lambda r, v, res: {"nux": float(twiss(r)["nux"])})

Под капотом — те же функции, что у паспорта с ошибками и скриптов СИЛА: `orbit_correct` (отклик по матрицам переноса,
протяжка `_thread`, SVD, гомотопия), `MachineVariant` (ошибки базовыми возмущениями ядра). Корректоры — элементы
вида kicker, датчики — вида monitor (нет датчиков — выходы всех элементов).
"""
from __future__ import annotations

from typing import Callable, Dict, Iterable, List, Optional

import numpy as np

from .variant import MachineVariant


def ring(machine, nsl: int = 8, **kw):
    """Кольцо ядра для машины (паспорт — энергия, ВЧ — из документа); kw — как response.make_ring."""
    from .response import make_ring
    return make_ring(machine, nsl=nsl, **kw)


def random_errors(machine, tolerances: Dict[str, dict], seed: int, cutoff: float = 2.5) -> MachineVariant:
    """Ошибки одной машины (MachineVariant.random): {селектор: {dx, dy, dz, dyaw, dpitch, droll, field}}."""
    return MachineVariant.random(machine, tolerances, seed, cutoff=cutoff)


def bpm_rows(r) -> np.ndarray:
    import orbit_infer as oi
    rows = np.asarray(oi.monitor_rows(r), int)
    return rows if len(rows) else np.arange(r.n_mag)


def orbit_response(ideal, correctors: Optional[Iterable[int]] = None, bpms: Optional[Iterable[int]] = None,
                   threading: bool = True) -> dict:
    """Отклик замкнутой орбиты (Rx, Ry) и траектории первого прохода (Tx, Ty — для протяжки) в BPM на кики
    корректоров — аналитически по матрицам переноса; ideal возвращается в чистое состояние."""
    import orbit_correct as oc
    corr = oc.corrector_indices(ideal) if correctors is None else [int(c) for c in correctors]
    if not corr:
        raise ValueError("в машине нет корректоров (элементов вида kicker)")
    bpm = bpm_rows(ideal) if bpms is None else np.asarray(list(bpms), int)
    resp = oc.response_matrix(ideal, corr, bpm)
    if threading:
        resp["Tx"], resp["Ty"] = oc.threading_response(ideal, corr, bpm)
    return resp


def correct_orbit(r, resp: dict, iters: int = 4, rcond: float = 1e-2, aperture: float = 0.012) -> dict:
    """Коррекция орбиты кольца r (ошибки — базовые возмущения): протяжка, если замкнутой орбиты нет, затем SVD.
    Возврат dict(ok, co, thx, thy, threaded, rms_before (x, y), rms_after (x, y)); ok=False — орбиту не вернуть."""
    import orbit_correct as oc
    import ring_analysis as ra
    rms = lambda a: float(np.sqrt(np.mean(np.asarray(a, float) ** 2))) if len(a) else 0.0
    r.apply_perturb()
    co0 = ra.closed_orbit(r, dims=4)
    before = None
    if np.all(np.isfinite(co0)):
        o = r.track_elements([co0])[0]
        before = (rms(o[resp["bpm"], 0]), rms(o[resp["bpm"], 2]))
    res = oc.correct(r, resp, iters=iters, rcond=rcond, aperture=aperture)
    if res is None:
        return dict(ok=False, threaded=None, rms_before=before, rms_after=None)
    return dict(ok=True, co=res["co"], thx=res["thx"], thy=res["thy"], threaded=bool(res["threaded"]),
                rms_before=before, rms_after=(rms(res["orb_after"][0]), rms(res["orb_after"][1])))


def ensemble(machine, tolerances: Dict[str, dict], seeds: Iterable[int], task: Optional[Callable] = None,
             correct: bool = True, nsl: int = 8, cutoff: float = 2.5, iters: int = 4, rcond: float = 1e-2,
             aperture: float = 0.012, progress: Optional[Callable[[str], None]] = None, **ring_kw) -> List[dict]:
    """Ансамбль случайных машин: на каждой — ошибки, (коррекция орбиты), task(r, v, res) → dict своих величин.
    Строка: seed, ok, threaded, rms_before/after (x, y), max|θ| корректоров + поля task. Неустойчивая машина —
    ok=False (и task не зовётся)."""
    ideal = ring(machine, nsl=nsl, **ring_kw)
    resp = orbit_response(ideal) if correct else None
    rows = []
    try:
        for seed in seeds:
            v = random_errors(machine, tolerances, seed, cutoff)
            r = v.on(ideal)
            try:
                if correct:
                    res = correct_orbit(r, resp, iters=iters, rcond=rcond, aperture=aperture)
                else:
                    import ring_analysis as ra
                    co = ra.closed_orbit(r, dims=4)
                    res = dict(ok=bool(np.all(np.isfinite(co))), co=co, threaded=False)
                row = {"seed": int(seed), "ok": res["ok"], "threaded": res.get("threaded"),
                       "rms_before": res.get("rms_before"), "rms_after": res.get("rms_after")}
                if res["ok"] and correct:
                    row["max_kick"] = (float(np.max(np.abs(res["thx"]))), float(np.max(np.abs(res["thy"]))))
                if res["ok"] and task is not None:
                    row.update(task(r, v, res) or {})
                rows.append(row)
                if progress:
                    progress(f"машина {seed}: {'орбита есть' if res['ok'] else 'орбиты нет'}")
            finally:
                r.close()
    finally:
        ideal.close()
    return rows
