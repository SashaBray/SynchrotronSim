# -*- coding: utf-8 -*-
"""Паспорт любой машины — структурой данных и HTML-отчётом (для решёток БД, конструктора и документов).

    from synchrotronsim import passport as pp
    d = pp.passport(lat_or_machine)                    # кольцо: геометрия, оптика, хроматизм, излучение, ∂ν/∂J…
    d = pp.passport(m, tracking=True, turns=512)       # + динамическая апертура, карта частот, импульсная апертура
    d["lin"]["nux"], d["rad"]["ex0"], d["geom"]["circumference"]
    pp.report(m, "passport.html", d=d)                  # тот же HTML, что facility_report.py (паспорт установки)

    d = pp.passport(line, twiss0=dict(beta_x=…, alpha_x=…, beta_y=…, alpha_y=…))   # открытая линия
    d["R"], d["twiss"]["betax"], d["final"]                                         # матрица линии, Твисс, конец

Кольцо считается теми же функциями, что `facility_report.py` (секции geometry, linear_optics, chroma, radiation,
detuning, families, footprint; трекинговые — auto_ranges/dynamic_aperture/freq_map/momentum_aperture), но ядро
строится по документу машины, а не по номеру решётки. Пределы проб амплитуды для трекинга — из паспорта БД
(machines.csv) или probes= (по умолчанию x 5 мм, y 3 мм, δ 3 %, порог потери 0,05 м).

ЧАСТИЦА И ПЕРЕХОД: d["particle"] — частица пучка (паспорт машины MachineMeta.particle или аргумент particle=;
по умолчанию электрон); d["transition"] — критическая энергия: γₜ = 1/√αc, p_t·c, E_t, γ опорной частицы,
η0 = αc − 1/γ² (знак: η0 < 0 — ниже перехода), α1 (= αc2 отображения ring_map) и нелинейный η1 (energy.slip_factor).
"""
from __future__ import annotations

import math
from typing import Any, Dict, Optional

import numpy as np
import os

os.environ.setdefault("SS_SECTOR", "1")       # секторное тело изгибов у Python-эталона (как ядро C++ и response) — до matrix_tracker

DEFAULT_PROBES = dict(x_probe_mm=5.0, y_probe_mm=3.0, d_probe_pct=3.0, loss_m=0.05)


def _machine(obj, lattice_id=990):
    from .lattice import Lattice
    if isinstance(obj, Lattice):
        return obj.machine(int(lattice_id))
    if hasattr(obj, "machine") and hasattr(obj, "track_elements"):      # кольцо ядра
        return obj.machine
    if isinstance(obj, (int, np.integer)):
        from .store import open_store
        return open_store().machine(int(obj))
    return obj


def info(machine, probes: Optional[dict] = None) -> dict:
    """Паспортные данные (энергия, ВЧ, суперпериоды, пределы проб) в виде facility_report.info_of."""
    from .machines import info_of
    inf = dict(DEFAULT_PROBES)
    inf.update(info_of(machine))
    inf.update(probes or {})
    return inf


def ring_of(machine, nsl=40, order=4, **kw):
    """Кольцо ядра машины (ext); particle= в kw — частица (иначе — паспорт машины, по умолчанию электрон)."""
    import ring_cpp
    if kw.get("particle", 1) is None:
        kw.pop("particle")
    inf = info(machine)
    return ring_cpp.CppRing(machine=machine, design_mev=float(inf["energy_mev"]), nsl=nsl, order=order,
                            backend="ext", **kw)


def particle_info(ring) -> Dict[str, Any]:
    """Частица кольца для паспорта: имя, масса (МэВ), заряд (e), аномалия, спин."""
    from . import particles as pt
    p = pt.of_ring(ring)
    return dict(name=p.name, mass_mev=p.mass_mev, charge=p.charge, anomaly=p.anomaly, spin=p.spin,
                is_electron=bool(p.is_electron))


def transition(alphac: float, pc_mev: float, particle=None, alpha1: Optional[float] = None) -> Dict[str, Any]:
    """Критическая энергия и скольжение при опорном импульсе p0c: gamma_t (1/√αc; αc ≤ 0 — перехода нет, inf),
    pc_t_mev (p_t·c = m·√(γₜ² − 1)), E_t_mev (m·γₜ), gamma (опорной частицы), eta0 = αc − 1/γ², below (η0 < 0 —
    ниже перехода: устойчивая фаза ВЧ острая), regime (текстом); при alpha1 (ΔC/C = αc·δ + α1·δ²) — eta1,
    нелинейный коэффициент скольжения (ΔT/T = η0·δ + η1·δ², energy.slip_factor)."""
    from . import energy as en, particles as pt
    p = pt.get(particle)
    gt = float(en.gamma_t(alphac))
    g = float(en.gamma(pc_mev, p))
    eta0 = float(en.slip_factor(alphac, pc_mev, p))
    out = dict(alphac=float(alphac), gamma_t=gt, pc_t_mev=float(en.transition_pc(alphac, p)),
               E_t_mev=p.mass_mev * gt if math.isfinite(gt) else float("inf"), gamma=g, eta0=eta0,
               below=bool(eta0 < 0),
               regime=("ниже перехода (η < 0)" if eta0 < 0 else "выше перехода (η > 0)" if eta0 > 0
                       else "на переходе (η = 0)"))
    if alpha1 is not None and math.isfinite(alpha1):
        out["alpha1"] = float(alpha1)
        out["eta1"] = float(en.slip_factor(alphac, pc_mev, p, alpha1=alpha1, delta=1.0)) - eta0
    return out


def passport(obj, tracking: bool = False, turns: int = 512, nsl: int = 40, probes: Optional[dict] = None,
             twiss0: Optional[dict] = None, orbit0=None, lattice_id: int = 990, particle=None) -> Dict[str, Any]:
    """Паспорт машины (Machine / lattice.Lattice / номер решётки / кольцо ядра). Кольцо — dict как
    facility_report.analyze (+ particle, transition); открытая линия — line_passport (нужен twiss0 для функций
    Твисса). particle — частица (None — из паспорта машины, по умолчанию электрон)."""
    m = _machine(obj, lattice_id)
    if m.meta is not None and m.meta.is_line:
        return line_passport(m, twiss0=twiss0, orbit0=orbit0, nsl=nsl, particle=particle)
    import facility_report as fr
    inf = info(m, probes)
    ring = ring_of(m, nsl=nsl, particle=particle)
    try:
        out = dict(lattice=int(m.lattice_id), label=inf["label"], turns=int(turns), fast=not tracking,
                   fingerprint=m.fingerprint)
        out["particle"] = particle_info(ring)
        out["geom"] = fr.geometry(ring, inf)
        out["lin"] = fr.linear_optics(ring, inf)
        out["struct"] = fr.detect_structures(ring, out["lin"], inf["superperiods"])
        out["chroma"] = fr.chroma(ring)
        a1 = out["chroma"].get("alphac2") if isinstance(out["chroma"], dict) else None   # α1 = αc2 (ring_map)
        out["transition"] = transition(out["lin"]["alphac"], float(ring.design_mev), ring.particle,
                                       None if a1 is None else float(a1))
        out["rad"] = fr.radiation(ring, inf)
        out["detune"] = fr.detuning(ring)
        out["fam"] = fr.families(ring)
        out["foot"] = fr.footprint(out["lin"], out["detune"])
        if tracking:
            co, xe, ye, dpos, dneg = fr.auto_ranges(ring, inf, turns)
            out["ranges"] = dict(xe=xe, ye=ye, dpos=dpos, dneg=dneg)
            out["da"] = fr.dynamic_aperture(ring, inf, turns, co, xe, ye)
            out["fma"] = fr.freq_map(ring, inf, out["lin"], turns, co, xe, ye)
            out["mom"] = fr.momentum_aperture(ring, inf, turns, co, xe, dpos, dneg)
        return out
    finally:
        ring.close()


def line_passport(machine, twiss0: Optional[dict] = None, orbit0=None, nsl: int = 40, particle=None) -> Dict[str, Any]:
    """Паспорт открытой линии: геометрия (длина, элементы по видам, Σ угла), матрица переноса 6×6 R старт → финиш
    (вокруг входа пучка orbit0), матрицы до выхода каждого элемента, функции Твисса от twiss0 и их значения на
    финише. twiss0 не задан — периодическое решение линии (twiss0_source = "periodic"); его нет — без Твисса,
    причина в twiss_error."""
    import ring_analysis as ra
    inf = info(machine)
    ring = ring_of(machine, nsl=nsl, twiss0=twiss0, orbit0=orbit0, particle=particle)
    try:
        z0 = ra.closed_orbit(ring)
        _, R, orb = ra.transfer_matrices(ring, orbit=z0)
        kinds: Dict[str, int] = {}
        for k in ring.kinds:
            kinds[k] = kinds.get(k, 0) + 1
        D = ring.describe()
        out = dict(lattice=int(machine.lattice_id), label=inf["label"], line=True, fingerprint=machine.fingerprint,
                   geom=dict(length=float(ring.circumference), energy_mev=float(inf["energy_mev"]),
                             start_m=float(machine.meta.start_m), finish_m=float(machine.meta.finish_m),
                             kinds=kinds, n_elements=int(ring.n_mag),
                             sum_angle=float(np.sum(np.abs(D["theta0"])))),
                   s=np.append(np.asarray(ring.s_out, float), float(ring.circumference)),
                   names=list(ring.names) + ["финиш"], R=R[-1], R_elements=R, orbit=orb, orbit0=z0,
                   particle=particle_info(ring))
        try:                                            # не задан — периодическое решение линии (если есть)
            tw = ra.twiss(ring, orbit=z0)
        except ValueError as e:
            tw = None
            out["twiss_error"] = str(e)
        if tw is not None:
            out["twiss"] = {k: np.asarray(tw[k]) for k in ("betax", "betay", "alphax", "alphay", "psix", "psiy",
                                                           "etax", "etaxp", "etay", "etayp")}
            out["twiss0"] = dict(tw["twiss0"]) if "twiss0" in tw else dict(twiss0 or {})
            out["twiss0_source"] = tw.get("twiss0_source", "задан")
            out["final"] = {k: float(v[-1]) for k, v in out["twiss"].items()}
            out["final"].update(mux=float(tw["nux"]), muy=float(tw["nuy"]))
        return out
    finally:
        ring.close()


def report(obj, path: str, d: Optional[dict] = None, **kw) -> str:
    """HTML-отчёт паспорта: кольцо — тот же, что facility_report.py; линия — матрица, Твисс, таблица финиша."""
    d = d if d is not None else passport(obj, **kw)
    if d.get("line"):
        html = _line_html(d)
    else:
        import facility_report as fr
        html = fr.build_html(d)
        extra = _transition_html(d)
        if extra:                                       # частица и переход — отдельной таблицей в конце отчёта
            html = html.replace("</body>", extra + "</body>", 1) if "</body>" in html else html + extra
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        f.write(html)
    return path


def _transition_html(d) -> str:
    """Таблица «частица и критическая энергия» паспорта кольца (пусто, если данных нет)."""
    pa, tr = d.get("particle"), d.get("transition")
    if not pa or not tr:
        return ""
    f = lambda v, n=6: "—" if v is None or (isinstance(v, float) and not math.isfinite(v)) else f"{v:.{n}g}"
    rows = [("частица", f"{pa['name']}: m = {pa['mass_mev']:.9g} МэВ, q = {pa['charge']:+g} e, "
                        f"a = {pa['anomaly']:.6g}"),
            ("γ опорной частицы", f(tr["gamma"])),
            ("критический γₜ = 1/√αc", f(tr["gamma_t"])),
            ("импульс перехода p_t·c", f"{f(tr['pc_t_mev'])} МэВ"),
            ("энергия перехода E_t = m·γₜ", f"{f(tr['E_t_mev'])} МэВ"),
            ("скольжение η0 = αc − 1/γ²", f"{f(tr['eta0'])} — {tr['regime']}")]
    if "eta1" in tr:
        rows += [("α1 (ΔC/C = αc·δ + α1·δ²)", f(tr["alpha1"])),
                 ("η1 (ΔT/T = η0·δ + η1·δ²)", f(tr["eta1"]))]
    body = "".join(f"<tr><td>{a}</td><td>{b}</td></tr>" for a, b in rows)
    return f"<h2>Частица и критическая энергия</h2><table>{body}</table>"


def _line_html(d) -> str:
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots
    g = d["geom"]
    pa = d.get("particle") or {}
    rows = [("длина линии", f"{g['length']:.6f} м"), ("энергия (p0c)", f"{g['energy_mev']:.1f} МэВ"),
            ("частица", f"{pa.get('name', 'electron')}: m = {pa.get('mass_mev', 0.51099895069):.9g} МэВ, "
                        f"q = {pa.get('charge', -1.0):+g} e"),
            ("элементов", str(g["n_elements"])), ("по видам", ", ".join(f"{k} {v}" for k, v in g["kinds"].items())),
            ("Σ|угол изгиба|", f"{g['sum_angle']:.6g} рад"),
            ("старт → первый элемент", f"{g['start_m']:.4f} м"), ("последний элемент → финиш", f"{g['finish_m']:.4f} м")]
    if d.get("final"):
        f = d["final"]
        src = {"periodic": "периодическое решение линии", "задан": "заданы"}.get(d.get("twiss0_source"), "")
        t0 = d.get("twiss0") or {}
        rows += [("начальные β_x / β_y, α_x / α_y", f"{t0.get('beta_x', float('nan')):.6g} / "
                  f"{t0.get('beta_y', float('nan')):.6g} м, {t0.get('alpha_x', float('nan')):.6g} / "
                  f"{t0.get('alpha_y', float('nan')):.6g} ({src})"),
                 ("β_x / β_y на финише", f"{f['betax']:.6g} / {f['betay']:.6g} м"),
                 ("α_x / α_y на финише", f"{f['alphax']:.6g} / {f['alphay']:.6g}"),
                 ("η_x / η_x′ на финише", f"{f['etax']:.6g} м / {f['etaxp']:.6g}"),
                 ("набег фазы μ_x / μ_y", f"{f['mux']:.6g} / {f['muy']:.6g} (×2π)")]
    if d.get("twiss_error"):
        rows.append(("функции Твисса", d["twiss_error"]))
    tbl = "".join(f"<tr><td>{a}</td><td>{b}</td></tr>" for a, b in rows)
    R = d["R"]
    rtab = "".join("<tr>" + "".join(f"<td>{R[i, j]:+.6e}</td>" for j in range(6)) + "</tr>" for i in range(6))
    fig_html = ""
    if d.get("twiss"):
        t, s, names = d["twiss"], d["s"], d["names"]
        fig = make_subplots(rows=2, cols=1, shared_xaxes=True, vertical_spacing=0.08,
                            subplot_titles=("функции β, м", "дисперсия η_x, м"))
        for key, nm, col in (("betax", "β_x", "#1f77b4"), ("betay", "β_y", "#d62728")):
            fig.add_trace(go.Scatter(x=s, y=t[key], name=nm, mode="lines+markers", marker=dict(size=4),
                                     line=dict(color=col, width=1.5), text=names,
                                     hovertemplate="s = %{x:.4f} м<br>" + nm + " = %{y:.6g} м<br>%{text}<extra></extra>"),
                          row=1, col=1)
        fig.add_trace(go.Scatter(x=s, y=t["etax"], name="η_x", mode="lines+markers", marker=dict(size=4),
                                 line=dict(color="#2ca02c", width=1.5), text=names,
                                 hovertemplate="s = %{x:.4f} м<br>η_x = %{y:.6g} м<br>%{text}<extra></extra>"),
                      row=2, col=1)
        fig.update_xaxes(title_text="s, м", row=2, col=1)
        fig.update_layout(height=640, hovermode="closest", margin=dict(l=60, r=20, t=40, b=40))
        fig_html = fig.to_html(full_html=False, include_plotlyjs="inline")
    style = ("body{font-family:system-ui,sans-serif;margin:24px;color:#222;background:#fff}table{border-collapse:"
             "collapse;margin:12px 0}td{border:1px solid #ccc;padding:4px 10px;font-variant-numeric:tabular-nums}"
             "h1{font-size:20px}h2{font-size:16px;margin-top:24px}")
    return (f"<!doctype html><html lang='ru'><head><meta charset='utf-8'><meta name='viewport' "
            f"content='width=device-width,initial-scale=1'><title>Паспорт линии</title><style>{style}</style></head>"
            f"<body><h1>SynchrotronSim — паспорт линии: {d['label']}</h1><table>{tbl}</table>"
            f"<h2>Матрица переноса старт → финиш (x, px, y, py, t, δ)</h2><table>{rtab}</table>"
            f"{'<h2>Функции Твисса от заданных у старта</h2>' + fig_html if fig_html else ''}</body></html>")
