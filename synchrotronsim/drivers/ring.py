# -*- coding: utf-8 -*-
"""Задачи на кольце для драйверов: ручки нелинейной оптики → показатели машины.

Ручка — ОТНОСИТЕЛЬНОЕ изменение силы группы семейств, v = Δk/k₀ (k2 у секступолей, k3 у октуполей; v = 0 —
проект, v = −1 — семейство выключено). Хроматизм можно держать на проектном (или заданном) значении двумя
группами-«замками» (lock): после ручек замки подбираются Ньютоном по ξ1 (якобиан 2×2 на проекте), их
значения выдаются как выходы lock_<группа>. Так поставлена задача MOGA у колец 4-го поколения: гармонические
семейства свободны, хроматические держат ξ.

Выходы одной оценки (метрики выбираются в RingSpec.metrics):
    всегда: stable (1/0 — устойчивость по собственным модам), nux, nuy (дробные), xi_x, xi_y (ξ1), xi_err
            (max |ξ1 − цель|, если есть замки), lock_* ;
    da:     da_xp, da_xm, da_yp, da_ym [мм] — по осям от замкнутой орбиты (co_existence.da_lines), turns оборотов,
            с камерами ядра (apertures.csv); da_area [мм²] — эллипс с полуосями (xp+xm)/2, (yp+ym)/2;
    ma:     ma_p, ma_m [%] — импульсный аксептанс в точке старта без ВЧ (δ постоянна: хроматическое сужение и
            резонансы), ma = min(ma_p, |ma_m|);
    life:   life_h [ч] — время жизни Тушека: локальный аксептанс трекингом с ВЧ и излучением в точках одной
            ячейки (touschek.lma_track), пучок с идеала — как в опыте co_existence --touschek track.
Неустойчивая машина или машина без орбиты — честные нули ДА/аксептанса и stable = 0 (не ошибка оценки).

    spec = RingSpec(lattice=26, knobs={"SD1A": ["SD1A", "SJ1A"]}, lock=[["SF2A", "SF2E"], ["SD1B", "SD1D"]])
    ev = Evaluator(evaluate, vocs, setup=setup, setup_args=(spec,), workers=12, journal="moga.jsonl")
"""
from __future__ import annotations

import os
from dataclasses import asdict, dataclass, field
from typing import Any, Dict, List, Optional, Sequence

import numpy as np

METRICS = ("da", "ma", "life")


@dataclass
class RingSpec:
    lattice: int = 26
    nsl: int = 8
    slices: str = "tight"                                  # tight — срезы по типам как в кокпите; none — только nsl
    turns: int = 256                                       # обороты ДА и аксептанса в точке старта
    knobs: Dict[str, List[str]] = field(default_factory=dict)
    lock: List[List[str]] = field(default_factory=list)    # [] или две группы семейств (держат ξ1 x и y)
    xi_target: Optional[List[float]] = None                # None — ξ1 проекта
    xi_tol: float = 0.02
    metrics: List[str] = field(default_factory=lambda: ["da", "ma"])
    da_xmax: float = 12e-3
    da_ymax: float = 8e-3
    da_coarse: int = 10
    da_fine: int = 5
    ma_dmax: float = 0.08
    ma_coarse: int = 12
    ma_fine: int = 6
    ws: Optional[str] = None                               # рабочая папка возмущённой машины (как есть)
    life: Dict[str, Any] = field(default_factory=lambda: dict(bunch_ma=1.0, coupling=0.1, lma_turns=256,
                                                              lma_stride=4, lma_coarse=12, lma_fine=6,
                                                              rf_phase=165.0))

    def __post_init__(self):
        bad = [m for m in self.metrics if m not in METRICS]
        if bad:
            raise ValueError(f"RingSpec: метрики {bad}, допустимы {METRICS}")
        if self.lock and len(self.lock) != 2:
            raise ValueError("RingSpec.lock: нужны ровно две группы семейств (ξx, ξy) или ни одной")

    def to_dict(self):
        return asdict(self)


def _fam_name(dev: str) -> str:
    from synchrotronsim.machines import family
    return str(family(dev)).split("_")[-1]


def _elements(ring, families: Sequence[str]):
    """Индексы секступолей/октуполей кольца из семейств (имя — хвост после «_», напр. SD1A)."""
    want = set(families)
    out = []
    for j, m in enumerate(ring.mags):
        if m.kind in ("sext", "oct") and _fam_name(m.dev) in want:
            out.append(j)
    found = {_fam_name(ring.mags[j].dev) for j in out}
    miss = want - found
    if miss:
        raise ValueError(f"семейства {sorted(miss)} не найдены среди секступолей/октуполей решётки")
    return out


def _strength(m):
    return ("DK2", float(m.k2)) if m.kind == "sext" else ("DK3", float(m.k3))


def _ring(spec: RingSpec, **kw):
    import facility_report as fr
    import ring_cpp
    inf = dict(fr.info_of(spec.lattice))
    inf["_id"] = spec.lattice
    nsl_dev = None
    if spec.slices == "tight":
        from synchrotronsim.convergence import cockpit_slices
        nsl_dev, _ = cockpit_slices(spec.lattice)
    args = dict(lattice=spec.lattice, design_mev=inf["energy_mev"], nsl=spec.nsl, order=4)
    if nsl_dev:
        args["nsl_dev"] = dict(nsl_dev)
    if spec.ws:
        args["ws"] = spec.ws
    args.update(kw)
    return ring_cpp.CppRing(**args), inf


def setup(spec: RingSpec) -> Dict[str, Any]:
    """Контекст рабочего процесса: кольцо, элементы ручек и замков, якобиан хроматизма, пучок для Тушека."""
    os.environ.setdefault("SS_SECTOR", "1")
    if isinstance(spec, dict):
        spec = RingSpec(**spec)
    ring, inf = _ring(spec)
    ring.set_threads(1)
    ctx: Dict[str, Any] = dict(spec=spec, ring=ring, inf=inf)
    ctx["knob_el"] = {k: _elements(ring, fams) for k, fams in spec.knobs.items()}
    ctx["lock_el"] = [_elements(ring, g) for g in spec.lock]
    ctx["k0"] = {j: _strength(ring.mags[j]) for els in list(ctx["knob_el"].values()) + ctx["lock_el"] for j in els}
    ctx["xi0"] = _xi(ring)
    if spec.lock:
        h = 0.01
        J = np.zeros((2, 2))
        for c in range(2):
            u = np.zeros(2)
            u[c] = h
            _apply(ctx, {}, u)
            xp = _xi(ring)
            u[c] = -h
            _apply(ctx, {}, u)
            xm = _xi(ring)
            J[:, c] = (np.asarray(xp) - np.asarray(xm)) / (2 * h)
        ring.apply_perturb()
        ctx["J"] = J
    ctx["xi_t"] = np.asarray(spec.xi_target if spec.xi_target is not None else ctx["xi0"], float)
    if "life" in spec.metrics:
        _setup_life(ctx)
    return ctx


def _xi(ring, d=1e-3):
    """ξ1 центральной разностью тюнов при δ = ±d (две замкнутые орбиты вне импульса вместо девяти у
    ra.chromaticity): ошибка ξ3·d²/6 — у реш. 26 (ξ3 ≈ −1,8·10⁴) 0,003; цель замков считается так же."""
    import ring_analysis as ra
    q = []
    for s in (+d, -d):
        _, M = ra.one_turn_matrix(ring, s)
        q.append(ra.tunes_from_matrix(M))
    dq = (np.asarray(q[0], float) - np.asarray(q[1], float) + 0.5) % 1.0 - 0.5
    return (dq / (2 * d)).tolist()


def _perturb(ctx, knob_vals: Dict[str, float], u):
    """Списки DK2/DK3: ручки (относительные) + замки u (относительные, поверх ручек)."""
    dk2, dk3 = {}, {}
    rel: Dict[int, float] = {}
    for k, v in knob_vals.items():
        for j in ctx["knob_el"][k]:
            rel[j] = rel.get(j, 0.0) + float(v)
    for g, els in enumerate(ctx["lock_el"]):
        for j in els:
            rel[j] = rel.get(j, 0.0) + float(u[g])
    for j, r in rel.items():
        cmd, k0 = ctx["k0"][j]
        (dk2 if cmd == "DK2" else dk3)[j] = r * k0
    return list(dk2.items()), list(dk3.items())


def _apply(ctx, knob_vals, u):
    dk2, dk3 = _perturb(ctx, knob_vals, u)
    ctx["ring"].apply_perturb(dk2s=dk2, dk3s=dk3)
    if ctx.get("rr") is not None:
        ctx["rr"].apply_perturb(dk2s=dk2, dk3s=dk3)
    return dk2, dk3


def _setup_life(ctx):
    import facility_report as fr
    import touschek
    spec, ring, inf = ctx["spec"], ctx["ring"], ctx["inf"]
    lf = dict(spec.life)
    ring.rf = dict(volt_mv=inf["rf"][0], harmonic=inf["rf"][1])
    try:
        rad = fr.radiation(ring, inf)
    finally:
        ring.rf = None
    E, V, h = inf["energy_mev"], inf["rf"][0], inf["rf"][1]
    sz = ring.circumference * rad["Sdelta0"] * np.sqrt(abs(rad["alphac"]) * E
                                                       / (2 * np.pi * h * np.sqrt(V ** 2 - rad["U0"] ** 2)))
    N = lf["bunch_ma"] * 1e-3 * ring.circumference / touschek.C_LIGHT / touschek.E_CHARGE
    ex = rad["ex0"]
    devs = [str(m.dev) for m in ring.mags]
    per_cell = ring.n_mag // inf["superperiods"] + 1
    cell = [i for i in range(min(per_cell, ring.n_mag)) if not (devs[i].endswith(("UPM", "UPP")) and i % 6)]
    ctx["life"] = dict(beam=touschek.beam(E, ex, lf["coupling"] * ex, rad["Sdelta0"], sz, N),
                       rows=np.array(cell[::int(lf["lma_stride"])], int), cells=inf["superperiods"], **lf)
    rr, _ = _ring(spec, sr=True, rf=dict(volt_mv=V, harmonic=h, phase_deg=lf["rf_phase"]))
    rr.set_threads(1)
    ctx["rr"] = rr


def _ma(ring, co, turns, limit, dmax, coarse, fine):
    """Импульсный аксептанс в точке старта без ВЧ: (δ+, δ−) — последний выживший до первой потери."""
    import ring_analysis as ra

    def alive(ds):
        st = np.tile(co, (len(ds), 1)).astype(float)
        st[:, 5] += ds
        st[:, 0] += 1e-6                                   # малая бетатронная затравка
        return ra.survived_turns(ring.track_tbt(st, turns, limit=limit), limit=limit) >= turns
    g = np.linspace(dmax / coarse, dmax, coarse)
    ok = alive(np.r_[g, -g])
    lo, hi = [], []
    for o in (ok[:coarse], ok[coarse:]):
        lost = np.where(~o)[0]
        if not lost.size:
            lo.append(g[-1]); hi.append(None)
        else:
            lo.append(g[lost[0] - 1] if lost[0] > 0 else 0.0); hi.append(g[lost[0]])
    fg = [np.linspace(a, b, fine + 2)[1:-1] if b is not None else np.array([]) for a, b in zip(lo, hi)]
    ds = np.r_[fg[0], -fg[1]]
    okf = alive(ds) if ds.size else np.array([], bool)
    out = []
    for s, (a0, f, o) in enumerate(zip(lo, fg, (okf[:fg[0].size], okf[fg[0].size:]))):
        lost = np.where(~o)[0]
        out.append(float(f[-1] if f.size and not lost.size else (f[lost[0] - 1] if lost.size and lost[0] > 0
                                                                   else a0)))
    return out[0], -out[1]


def evaluate(inputs: Dict[str, Any], ctx: Dict[str, Any]) -> Dict[str, Any]:
    import ring_analysis as ra
    spec, ring = ctx["spec"], ctx["ring"]
    knob_vals = {k: float(inputs[k]) for k in spec.knobs if k in inputs}
    out: Dict[str, Any] = {}
    u = np.zeros(2)
    try:
        _apply(ctx, knob_vals, u)
        xi = _xi(ring)
        if spec.lock:
            Jinv = np.linalg.inv(ctx["J"])
            for _ in range(5):
                r = np.asarray(xi) - ctx["xi_t"]
                if np.max(np.abs(r)) < spec.xi_tol:
                    break
                u = u - Jinv @ r
                _apply(ctx, knob_vals, u)
                xi = _xi(ring)
            out["xi_err"] = float(np.max(np.abs(np.asarray(xi) - ctx["xi_t"])))
            for g, grp in enumerate(spec.lock):
                out["lock_" + "+".join(grp)] = float(u[g])
        out["xi_x"], out["xi_y"] = float(xi[0]), float(xi[1])
        if not np.all(np.isfinite(xi)) or not np.all(np.isfinite(u)):
            raise ValueError("хроматизм не определён (машина вне импульса неустойчива)")
    except (RuntimeError, np.linalg.LinAlgError, ValueError, KeyError, IndexError) as e:
        out.update(stable=0, xi_x=float("nan"), xi_y=float("nan"), _note=f"хроматизм: {e}")
        return _zeros(spec, out)
    try:
        co = ra.closed_orbit(ring, dims=4)
        _, M = ra.one_turn_matrix(ring, orbit=co)
        nux, nuy, _, _ = ra.eigen_tunes(M)
    except (RuntimeError, np.linalg.LinAlgError, ValueError):
        co, nux, nuy = None, float("nan"), float("nan")
    stable = co is not None and bool(np.all(np.isfinite(co)) and np.isfinite(nux) and np.isfinite(nuy))
    out.update(stable=int(stable), nux=float(nux), nuy=float(nuy))
    if not stable:
        return _zeros(spec, out)
    limit = ctx["inf"]["loss_m"]
    if "da" in spec.metrics:
        from co_existence import da_lines
        d = da_lines(ring, co, spec.turns, limit, spec.da_xmax, spec.da_ymax, spec.da_coarse, spec.da_fine)
        out.update(da_xp=d[0] * 1e3, da_xm=d[1] * 1e3, da_yp=d[2] * 1e3, da_ym=d[3] * 1e3,
                   da_area=float(np.pi * (d[0] + d[1]) * (d[2] + d[3]) / 4 * 1e6))
    if "ma" in spec.metrics:
        p, m = _ma(ring, co, spec.turns, limit, spec.ma_dmax, spec.ma_coarse, spec.ma_fine)
        out.update(ma_p=p * 100, ma_m=m * 100, ma=min(p, -m) * 100)
    if "life" in spec.metrics:
        out.update(_life(ctx, co))
    return out


def _zeros(spec, out):
    if "da" in spec.metrics:
        out.update(da_xp=0.0, da_xm=0.0, da_yp=0.0, da_ym=0.0, da_area=0.0)
    if "ma" in spec.metrics:
        out.update(ma_p=0.0, ma_m=0.0, ma=0.0)
    if "life" in spec.metrics:
        out.update(life_h=0.0)
    return out


def _life(ctx, co):
    import ring_analysis as ra
    import touschek
    from co_existence import _tile
    ring, rr, lf = ctx["ring"], ctx["rr"], ctx["life"]
    try:
        tw = ra.twiss(ring, orbit=co)
    except (RuntimeError, np.linalg.LinAlgError, ValueError):
        return dict(life_h=0.0, _note="оптика неустойчива")
    opt = {k: np.asarray(tw[k]) for k in ("betax", "alphax", "etax", "etaxp", "betay", "alphay", "etay", "etayp")}
    s = np.asarray(tw["s"])
    C = ring.circumference
    co6 = ra.closed_orbit(rr, dims=6)
    if not np.all(np.isfinite(co6)):
        return dict(life_h=0.0, _note="нет 6D-орбиты")
    dpc, dnc = touschek.lma_track(rr, lf["rows"], co6, turns=int(lf["lma_turns"]), coarse=int(lf["lma_coarse"]),
                                  fine=int(lf["lma_fine"]))
    per = C / lf["cells"]
    dp, dn = _tile(s, s[lf["rows"]], dpc, per), _tile(s, s[lf["rows"]], dnc, per)
    Rp, Rm = touschek.local_rates(opt, lf["beam"], dp, dn)
    return dict(life_h=touschek.lifetime(s, Rp, Rm, C) / 3600.0, lma_p_med=float(np.median(dpc)) * 100,
                lma_n_med=float(np.median(dnc)) * 100)
