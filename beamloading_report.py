# -*- coding: utf-8 -*-
"""HTML-отчёт инструмента 12: нагрузка пучком, LLRF, схемы заполнения (beamloading_check.py). Значения под курсором.

    py -3.14 beamloading_report.py      # → workspace/results/html/beamloading.html
"""
import json
import math
import os
import sys

import numpy as np
import plotly.graph_objects as go

import traj_analyzer as ta

OUT = os.path.join("workspace", "results", "beamloading")
HTML = os.path.join("workspace", "results", "html")
PAL = ["#2a6fdb", "#e0612c", "#2e9e5b", "#b04fc4", "#c9a227", "#5a6a7a"]
LAY = dict(margin=dict(l=70, r=20, t=50, b=50))


def load(name):
    p = os.path.join(OUT, f"{name}.json")
    if not os.path.exists(p):
        return None
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def table(title, head, rows, widths=None):
    cols = [list(c) for c in zip(*rows)] if rows else [[] for _ in head]
    f = go.Figure(go.Table(columnwidth=widths or [1] * len(head), header=dict(values=head, align="left"),
                           cells=dict(values=cols, align="left", height=24)))
    f.update_layout(title=title, margin=dict(l=10, r=10, t=40, b=10))
    return f, 110 + 26 * max(1, len(rows))


def fig_validate(v):
    fp, cf = v["fixed_point"], v["closed_form"]
    rows = [("равновесие жёстких сгустков — неподвижная точка карты трекинга (3HC, 50 мА)",
             f"Δτ {fp['dtau']:.1e} с, δ {fp['ddelta']:.1e} за оборот"),
            ("фазор равномерного заполнения против −kq·(1+d)/(1−d)", f"{cf['diff']:.1e} В из {abs(cf['closed']):.3e} В")]
    for r in v["robinson_passive"]:
        rows.append((f"Робинсон, пассивный резонатор n = 1, Δf {r['detune_hz'] / 1e3:+.0f} кГц: трекинг / формула, 1/с",
                     f"{r['tracking']:+.2f} / {r['formula']:+.2f}"))
    p = v["robinson_llrf"][0]["powers"]
    rows.append(("активный резонатор, оптимальная связь и компенсирующая расстройка: прямая = стенки + пучок, отражённая",
                 f"{p['forward'] / 1e3:.1f} = {p['wall'] / 1e3:.1f} + {p['beam'] / 1e3:.1f} кВт; {p['reflected'] / 1e3:+.3f} кВт"))
    g = v["gap_point"]
    rows.append(("пропуск 10 %, основной резонатор с LLRF: трекинг против равновесия жёстких сгустков",
                 f"{g['dmax'] * 1e15:.2f} фс (размах фазы по цугу {np.ptp(g['tau_ref']) * 1e12:.3f} пс)"))
    out = [table("A. Сверки модели (точечные сгустки)", ["проверка", "итог"], rows, [3, 1.4])]
    rows = []
    for r in v["robinson_llrf"]:
        lab = "без контура" if r["kp"] is None else (f"kp {r['kp']:g}, ki {r['ki']:g}"
                                                     + (f", прямая ОС G {r['direct']:g}" if r.get("direct") else ""))
        rows.append((lab, f"{r['tracking']:+.1f}", f"{r['formula']:+.1f}",
                     "устойчиво" if r["tracking"] < v["radiation_damping"] else "НЕУСТОЙЧИВО"))
    out.append(table(f"Мода 0 (Робинсон) с контуром LLRF, 200 мА: рост, 1/с — трекинг / формула с Z/(1+H·Z); затухание "
                     f"излучением {v['radiation_damping']:.1f} 1/с", ["контур", "трекинг", "формула", "с излучением"], rows,
                     [1.4, 1, 1, 1]))
    f = go.Figure()
    b = np.array(g["b"])
    f.add_trace(go.Scatter(x=b, y=np.array(g["tau_ref"]) * 1e12, mode="lines", name="равновесие жёстких сгустков",
                           line=dict(width=3, color=PAL[5]), hovertemplate="корзина %{x}<br>τ = %{y:.4f} пс<extra></extra>"))
    f.add_trace(go.Scatter(x=b, y=np.array(g["tau_track"]) * 1e12, mode="markers", name="трекинг (40 000 оборотов)",
                           marker=dict(size=3, color=PAL[0]), hovertemplate="корзина %{x}<br>τ = %{y:.4f} пс<extra></extra>"))
    f.update_layout(title="Переходная нагрузка основной ВЧ при пропуске 10 % (точечные сгустки, 200 мА)",
                    xaxis_title="корзина", yaxis_title="τ сгустка, пс", hovermode="closest", **LAY)
    out.append((f, 380))
    return out


def fig_scan(sc, sc100=None):
    rows = []
    for r in sc["rows"]:
        st = "растёт" if r["growth"] > 0.5 * sc["radiation_damping"] and r["coh"][-1] > 3 * r["coh"][5] else "устойчиво"
        rows.append((f"{r['detune_hz'] / 1e3:.0f}", f"{r['sigma_haissinski'] * 1e12:.2f}", f"{r['sigma_track'] * 1e12:.2f}",
                     f"{r['lengthening']:.2f}", f"{r['coh'][5] * 1e12:.2f} → {r['coh'][-1] * 1e12:.2f}", f"{r['growth']:+.0f}",
                     str(r["mode"]) if st == "растёт" else "—", st))
    if sc100:
        for r in sc100["rows"]:
            rows.append((f"{r['detune_hz'] / 1e3:.0f} (100 мА)", f"{r['sigma_haissinski'] * 1e12:.2f}", f"{r['sigma_track'] * 1e12:.2f}",
                         f"{r['lengthening']:.2f}", f"{r['coh'][5] * 1e12:.2f} → {r['coh'][-1] * 1e12:.2f}", f"{r['growth']:+.0f}", "—",
                         "растёт" if r["coh"][-1] > 3 * r["coh"][5] else "устойчиво"))
    out = [table(f"B1. Пассивный 3HC (R 16 МОм, Q 31 000), {sc['current'] * 1e3:.0f} мА, равномерно: расстройка — длина и "
                 f"устойчивость (трекинг {sc['n_macro']} макрочастиц/сгусток; затухание излучением "
                 f"{sc['radiation_damping']:.0f} 1/с; одна ВЧ σt {sc['sigma_t0'] * 1e12:.2f} пс)",
                 ["Δf, кГц", "σt Хаиссински, пс", "σt трекинг, пс", "удлинение", "СКО центроидов, пс", "рост, 1/с", "мода",
                  "итог"], rows, [0.9, 1, 1, 0.8, 1.3, 0.7, 0.5, 0.8])]
    f = go.Figure()
    for i, r in enumerate(sc["rows"]):
        f.add_trace(go.Scatter(x=r["turn"], y=np.array(r["coh"]) * 1e12, mode="lines", name=f"{r['detune_hz'] / 1e3:.0f} кГц",
                               line=dict(width=1.5, color=PAL[i % len(PAL)]), hovertemplate="оборот %{x}<br>%{y:.2f} пс"))
    f.update_layout(title="СКО центроидов по сгусткам (когерентное движение; уровень дробового шума — σt/√N)",
                    xaxis_title="оборот", yaxis_title="СКО центроидов, пс", yaxis_type="log", hovermode="x unified", **LAY)
    out.append((f, 380))
    return out


def fig_gap(g):
    out = []
    sm = lambda a: np.convolve(np.asarray(a), np.ones(16) / 16, mode="same")
    cases = g["cases"]
    n0 = g.get("no_hc")
    f = go.Figure()
    for i, c in enumerate(cases):
        b = np.array(c["b"])
        f.add_trace(go.Scatter(x=b[8:-8], y=sm(c["sigma"])[8:-8] * 1e12, mode="lines",
                               name=f"3HC {c['detune_hz'] / 1e3:.0f} кГц (равномерно {c['haissinski']['sigma_t'] * 1e12:.1f} пс)",
                               line=dict(width=2, color=PAL[i + 1]), hovertemplate="корзина %{x}<br>σt = %{y:.2f} пс<extra></extra>"))
    if n0:
        b0 = np.array(n0["b"])
        f.add_trace(go.Scatter(x=b0[8:-8], y=sm(n0["sigma"])[8:-8] * 1e12, mode="lines", name="без 3HC",
                               line=dict(width=2, color=PAL[0]), hovertemplate="корзина %{x}<br>σt = %{y:.2f} пс<extra></extra>"))
    f.update_layout(title=f"B2. Пропуск {1 - g['frac']:.0%}, 200 мА: длина сгустка по цугу (среднее по 16 сгусткам, "
                          f"{cases[0]['n_macro']} макрочастиц, усреднение последней трети прогона)",
                    xaxis_title="корзина", yaxis_title="σt, пс", hovermode="closest", **LAY)
    out.append((f, 380))
    f = go.Figure()
    for i, c in enumerate(cases):
        f.add_trace(go.Scatter(x=c["b"], y=np.array(c["tau"]) * 1e12, mode="markers", name=f"3HC {c['detune_hz'] / 1e3:.0f} кГц",
                               marker=dict(size=2, color=PAL[i + 1]), hovertemplate="корзина %{x}<br>⟨τ⟩ = %{y:.2f} пс<extra></extra>"))
    if n0:
        f.add_trace(go.Scatter(x=n0["b"], y=np.array(n0["tau"]) * 1e12, mode="markers", name="без 3HC",
                               marker=dict(size=2, color=PAL[0]), hovertemplate="корзина %{x}<br>⟨τ⟩ = %{y:.2f} пс<extra></extra>"))
    f.update_layout(title="Фаза (центроид) сгустков по цугу — переходная нагрузка", xaxis_title="корзина",
                    yaxis_title="⟨τ⟩, пс", hovermode="closest", **LAY)
    out.append((f, 380))
    f = go.Figure()
    for i, c in enumerate(cases):
        h = c["hist"]
        f.add_trace(go.Scatter(x=h["turn"], y=np.array(h["tau_mean"]) * 1e12, mode="lines", name=f"3HC {c['detune_hz'] / 1e3:.0f} кГц",
                               line=dict(width=1.5, color=PAL[i + 1]), hovertemplate="оборот %{x}<br>⟨τ⟩ = %{y:.2f} пс"))
    f.update_layout(title="Мода 0: средний по пучку центроид по оборотам (рост — неустойчивость при пропуске)",
                    xaxis_title="оборот", yaxis_title="⟨τ⟩ пучка, пс", hovermode="x unified", **LAY)
    out.append((f, 360))
    rows = []
    for c in cases:
        p = c["powers"]
        rows.append((f"{c['detune_hz'] / 1e3:.0f} кГц", f"{np.ptp(c['tau']) * 1e12:.1f}",
                     f"{np.min(np.convolve(c['sigma'], np.ones(16) / 16, 'valid')) * 1e12:.1f} … "
                     f"{np.max(np.convolve(c['sigma'], np.ones(16) / 16, 'valid')) * 1e12:.1f}",
                     f"{c['haissinski']['sigma_t'] * 1e12:.1f}", f"{c['mode0_early'] * 1e12:.1f} → {c['mode0_late'] * 1e12:.1f}",
                     f"{p['forward'] / 1e3:.0f} / {p['reflected'] / 1e3:.1f}"))
    if n0:
        rows.append(("без 3HC", f"{np.ptp(n0['tau']) * 1e12:.2f}",
                     f"{np.min(np.convolve(n0['sigma'], np.ones(16) / 16, 'valid')) * 1e12:.2f} … "
                     f"{np.max(np.convolve(n0['sigma'], np.ones(16) / 16, 'valid')) * 1e12:.2f}", "—", "—", "—"))
    out.append(table("Итоги пропуска", ["3HC", "размах фазы, пс", "σt по цугу, пс", "σt равномерно, пс",
                                        "мода 0: размах ⟨τ⟩ ранний → поздний, пс", "генератор: прямая / отражённая, кВт"],
                     rows, [0.7, 0.8, 1.1, 0.8, 1.4, 1.2]))
    return out


def fig_swap(s):
    a = np.array(s["neigh"])
    t = s["turn"]
    f = go.Figure()
    for i, lab in enumerate(("сосед −1", "сосед +1", "через 10 корзин")):
        f.add_trace(go.Scatter(x=t, y=a[:, i] * 1e12, mode="lines", name=lab, line=dict(width=1.5, color=PAL[i]),
                               hovertemplate="оборот %{x}<br>⟨τ⟩ = %{y:.3f} пс"))
    f.add_trace(go.Scatter(x=t, y=a[:, 3] * 1e12, mode="lines", name="новый сгусток", line=dict(width=1.5, color=PAL[3]),
                           hovertemplate="оборот %{x}<br>⟨τ⟩ = %{y:.3f} пс"))
    f.update_layout(title=f"B3. Swap-out корзины {s['killed']} (снят на обороте 0, новый на обороте 1), 3HC "
                          f"{s.get('detune_hz', 0) / 1e3:.0f} кГц: центроиды",
                    xaxis_title="оборот после swap-out", yaxis_title="⟨τ⟩, пс", hovermode="x unified", **LAY)
    out = [(f, 380)]
    f = go.Figure()
    for i, V in enumerate(s["V"]):
        V = np.array(V)
        f.add_trace(go.Scatter(x=t, y=(V / V[0] - 1) * 1e6, mode="lines", name=["основная ВЧ", "3HC"][i] if len(s["V"]) > 1 else "ВЧ",
                               line=dict(width=1.5, color=PAL[i]), hovertemplate="оборот %{x}<br>ΔV/V = %{y:.2f}·10⁻⁶"))
    f.update_layout(title="Средний за оборот |V| резонаторов относительно оборота 0", xaxis_title="оборот",
                    yaxis_title="ΔV/V, 10⁻⁶", hovermode="x unified", **LAY)
    out.append((f, 340))
    return out


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    fs = []
    v = load("validate")
    if v:
        fs += fig_validate(v)
    sc = load("scan_200ma")
    if sc:
        fs += fig_scan(sc, load("scan_100ma"))
    g = load("gap")
    if g:
        fs += fig_gap(g)
    s = load("swap")
    if s:
        fs += fig_swap(s)
    if not fs:
        raise SystemExit("нет итогов — запустите beamloading_check.py")
    os.makedirs(HTML, exist_ok=True)
    q = os.path.join(HTML, "beamloading.html")
    html = ta._assemble(26, "нагрузка пучком", "SynchrotronSim — нагрузка пучком, LLRF и схемы заполнения",
                        "инструмент 12: фазоры резонаторов, генератор, контуры LLRF, переходная нагрузка, swap-out", fs)
    with open(q, "w", encoding="utf-8") as f:
        f.write(html)
    print(f"→ {q}")


if __name__ == "__main__":
    main()
