# -*- coding: utf-8 -*-
"""HTML-отчёт инструмента 13: спин и поляризация (spin_check.py). Значения под курсором.

    py -3.14 spin_report.py      # → workspace/results/html/spin.html
"""
import json
import math
import os
import sys

import numpy as np
import plotly.graph_objects as go

import traj_analyzer as ta

OUT = os.path.join("workspace", "results", "spin")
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
    rows = [(f"спиновый тюн {t['ring']} {'с ВЧ: aγ(1+δ_s)' if t['rf'] else 'без ВЧ: aγ'}", f"{t['diff']:.1e}") for t in v["tunes"]]
    h = v["helix"]
    rows.append(("поворот на элементе против RK4 Т-БМТ по спирали (с членом B∥), max", f"{max(r['exact'] for r in h):.1e} "
                 f"(минимальная ось без B∥ — до {max(r['minimal_axis'] for r in h):.1e})"))
    st = v["st"]
    rows.append(("ДК идеальной Сибири против СТ", f"P {st['P_DK']:.6f} / {st['P_ST']:.6f}"))
    rows.append(("I3 по изгибам против интегралов излучения ring_matrix", f"{st['I3']:.6e} / {st['I3_radint']:.6e}"))
    rows.append(("константа: τ_СТ при 1 ГэВ, ρ = R = 1 м", f"{st['tau_1gev']:.3f} с (учебная 98,66)"))
    iv = v["invariance"]
    rows.append(("SLIM: спин из n(z) — max отклонение от n(z) за 300 оборотов (из n0 — для сравнения)",
                 f"{iv['from_nz']:.1e} ({iv['from_n0']:.1e})"))
    mc = v.get("montecarlo")
    if mc:
        rows.append(("Монте-Карло: равновесный σδ против интегралов излучения (нормировка шума ДК)",
                     f"{mc['sigma_delta_mc']:.3e} / {mc['sigma_delta0']:.3e}"))
        rows.append(("Монте-Карло без шума: max отклонение от n(z) у пучка равновесного размера", f"{mc['nonoise_max']:.1e}"))
    out = [table("Сверки (Сибирь-2 2,5 ГэВ и СИЛА-26 6 ГэВ)", ["проверка", "итог"], rows, [3, 1.4])]
    rows = [(f"{f['eps']:.2e}", f"{f['alpha']:.2e}", f"{math.pi * f['eps'] ** 2 / (2 * f['alpha']):.2f}", f"{f['track']:+.4f}",
             f"{f['formula']:+.4f}") for f in v["froissart_stora"]]
    out.append(table("Фруассар–Стора: пересечение резонанса деполяризатора (P_конец/P_начало)", ["ε", "α", "πε²/(2α)",
                                                                                                   "трекинг", "формула"], rows))
    if mc:
        tt = np.arange(1, len(mc["m2"]) + 1) * 10
        T0 = 124.13 / 299792458.0
        f = go.Figure()
        f.add_trace(go.Scatter(x=tt, y=mc["m2"], mode="lines", name="Монте-Карло (квантовое СИ ядра)",
                               line=dict(width=2, color=PAL[0]), hovertemplate="оборот %{x}<br>%{y:.3e}"))
        f.add_trace(go.Scatter(x=tt, y=2 * tt * T0 / mc["tau_dk"], mode="lines", name="линейная ДК: 2t/τ_dep",
                               line=dict(width=2, dash="dot", color=PAL[1]), hovertemplate="оборот %{x}<br>%{y:.3e}"))
        f.update_layout(title=f"Монте-Карло: ⟨α²+β²⟩ относительно n(z), Сибирь с ошибками, {mc['E']:.0f} МэВ — спиновый тюн "
                              f"{mc['nu']:.4f} = 6 + {mc['sideband']:.2f}·ν_s: τ_dep {mc['tau_mc']:.0f} ± {mc['tau_mc_err']:.0f} с "
                              f"против ДК {mc['tau_dk']:.0f} с", xaxis_title="оборот", yaxis_title="⟨α²+β²⟩",
                        hovermode="x unified", **LAY)
        out.append((f, 380))
    return out


def fig_sila(s):
    rows = []
    for k in ("6000", "3000"):
        if k not in s:
            continue
        r = s[k]
        p = r["parts"]; I3 = r["I3"]
        rows.append((f"{r['E'] / 1e3:.0f}", f"{r['nu']:.4f}", f"{r['tau_ST'] / 60:.1f} мин" if r["tau_ST"] < 7200 else
                     f"{r['tau_ST'] / 3600:.1f} ч", f"{r['P_DK'] * 100:.2f}",
                     f"{p['main']['I3'] / I3:.3f} / {p['reverse']['I3'] / I3:.3f} / {p['id']['I3'] / I3:.3f}",
                     f"{r['P_noid'] * 100:.2f} % за {r['tau_noid'] / 60:.1f} мин" if r["tau_noid"] < 7200 else
                     f"{r['P_noid'] * 100:.2f} % за {r['tau_noid'] / 3600:.1f} ч"))
    return [table("СИЛА-26 без ошибок: равновесная поляризация и время (Соколов–Тернов / ДК)",
                  ["E, ГэВ", "ν = aγ", "τ", "P, %", "доли I3: основные / обратные изгибы / полюса ИД", "без ИД"], rows,
                  [0.6, 0.8, 0.8, 0.6, 1.6, 1.2])]


def fig_scan(sc):
    R = sc["rows"]
    E = np.array([q["E"] for q in R]) / 1e3
    f = go.Figure()
    f.add_trace(go.Scatter(x=E, y=[q["P_DK"] * 100 for q in R], mode="lines+markers", name="P_ДК",
                           marker=dict(size=4, color=PAL[0]), line=dict(width=1.5, color=PAL[0]),
                           hovertemplate="E %{x:.4f} ГэВ<br>P %{y:.2f} %<extra></extra>"))
    f.update_layout(title=f"СИЛА-26 с ошибками (допуски ×{sc['f']:g}, seed {sc['seed']}, без коррекции: орбита y "
                          f"{sc['orbit']['y'] * 1e6:.0f} мкм): равновесная поляризация по энергии",
                    xaxis_title="E, ГэВ", yaxis_title="P_ДК, %", hovermode="closest", **LAY)
    out = [(f, 360)]
    f = go.Figure()
    f.add_trace(go.Scatter(x=E, y=[q["tau_dep"] for q in R], mode="lines+markers", name="τ_dep",
                           marker=dict(size=4, color=PAL[1]), line=dict(width=1.5, color=PAL[1]),
                           hovertemplate="E %{x:.4f} ГэВ<br>τ_dep %{y:.3e} с<extra></extra>"))
    f.add_trace(go.Scatter(x=E, y=[q["tau_DK"] for q in R], mode="lines", name="τ_ДК (поляризации)",
                           line=dict(width=1.5, color=PAL[0], dash="dot"),
                           hovertemplate="E %{x:.4f} ГэВ<br>τ %{y:.3e} с<extra></extra>"))
    tn = sc.get("tunes")
    if tn:
        for i, (nu, lab) in enumerate(((tn[0], "ν_x"), (tn[1], "ν_y"))):
            fr = nu - math.floor(nu)
            for k in range(13, 16):
                for sg in (1, -1):
                    ag = k + sg * fr
                    e = ag / 0.00115965218059 * 0.51099895069 / 1e3
                    if E.min() <= e <= E.max():
                        f.add_vline(x=e, line=dict(width=1, dash="dash", color=PAL[2 + i]),
                                    annotation_text=f"{k}{'+' if sg > 0 else '−'}{lab}", annotation_position="top")
    f.update_layout(title="Время деполяризации (линейная теория) и спиновые резонансы aγ = k ± ν", xaxis_title="E, ГэВ",
                    yaxis_title="с", yaxis_type="log", hovermode="closest", **LAY)
    out.append((f, 400))
    return out


def fig_rd(d):
    R = d["rows"]
    df = np.array([q["f"] for q in R]) - d["fc"]
    f = go.Figure()
    f.add_trace(go.Scatter(x=df, y=[q["P"] for q in R], mode="lines+markers", name="P после деполяризатора",
                           marker=dict(size=4, color=PAL[3]), line=dict(width=1.5, color=PAL[3]),
                           customdata=-df * d["dE_per_hz"] * 1e3,
                           hovertemplate="f − f_c = %{x:.0f} Гц (ΔE = %{customdata:.2f} кэВ)<br>P = %{y:.3f}<extra></extra>"))
    if d.get("fine"):
        F = d["fine"]
        f.add_trace(go.Scatter(x=np.array([q["f"] for q in F]) - d["fc"], y=[q["P"] for q in F], mode="lines+markers",
                               name="тонкий скан", marker=dict(size=4, color=PAL[1]), line=dict(width=1.5, color=PAL[1]),
                               customdata=-(np.array([q["f"] for q in F]) - d["fc"]) * d["dE_per_hz"] * 1e3,
                               hovertemplate="f − f_c = %{x:.0f} Гц (ΔE = %{customdata:.2f} кэВ)<br>P = %{y:.3f}<extra></extra>"))
    for m in range(-4, 5):
        f.add_vline(x=m * d["nus"] * d["f0"], line=dict(width=1, dash="dot", color=PAL[5]))
    f.update_layout(title=f"Резонансная деполяризация СИЛА-26, {d['E'] / 1e3:.0f} ГэВ: линия f_c = f0·(1 − {{aγ}}) = "
                          f"{d['fc']:.1f} Гц, синхротронные сателлиты (пунктир, ν_s {d['nus']:.4f}); "
                          f"{d['turns']} оборотов, 1 Гц ≙ {d['dE_per_hz'] * 1e3:.3f} кэВ",
                    xaxis_title="f − f_c, Гц", yaxis_title="P", hovermode="closest", **LAY)
    return [(f, 400)]


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    fs = []
    v = load("validate")
    if v:
        fs += fig_validate(v)
    s = load("sila26")
    if s:
        fs += fig_sila(s)
    sc = load("scan")
    if sc:
        fs += fig_scan(sc)
    d = load("rd")
    if d:
        fs += fig_rd(d)
    if not fs:
        raise SystemExit("нет итогов — запустите spin_check.py")
    os.makedirs(HTML, exist_ok=True)
    q = os.path.join(HTML, "spin.html")
    html = ta._assemble(26, "спин", "SynchrotronSim — спин и поляризация",
                        "инструмент 13: Т-БМТ по траектории ядра, SLIM, Соколов–Тернов и ДК, Монте-Карло, резонансная деполяризация", fs)
    with open(q, "w", encoding="utf-8") as f:
        f.write(html)
    print(f"→ {q}")


if __name__ == "__main__":
    main()
