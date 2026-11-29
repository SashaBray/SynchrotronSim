# -*- coding: utf-8 -*-
"""HTML-отчёт инструмента 11: шлюз в пультовую (gateway_check.py). Значения под курсором.

    py -3.14 gateway_report.py      # → workspace/results/html/gateway.html
"""
import json
import math
import os
import sys

import numpy as np
import plotly.graph_objects as go

import traj_analyzer as ta

OUT = os.path.join("workspace", "results", "gateway")
HTML = os.path.join("workspace", "results", "html")
PAL = ["#2a6fdb", "#e0612c", "#2e9e5b", "#b04fc4", "#c9a227", "#5a6a7a"]
HOV = dict(hovermode="x unified")
LAY = dict(margin=dict(l=70, r=20, t=50, b=50))


def g(v, fmt="{:.4g}"):
    return "—" if v is None or (isinstance(v, float) and not math.isfinite(v)) else fmt.format(v)


def table(title, head, rows, widths=None):
    cols = [list(c) for c in zip(*rows)] if rows else [[] for _ in head]
    f = go.Figure(go.Table(columnwidth=widths or [1] * len(head), header=dict(values=head, align="left"),
                           cells=dict(values=cols, align="left", height=24)))
    f.update_layout(title=title, margin=dict(l=10, r=10, t=40, b=10))
    return f, 110 + 26 * max(1, len(rows))


def fig_model(a):
    r = a["sp_roundtrip"]; q = a["rate"]
    rows = [("PV шлюза (BPM x/y — waveform, уставки и показания корректоров, контуры, мета)", str(a["n_pv"])),
            ("BPM / корректоров (линейная модель орбиты СИЛА-26, RingPlant)", f"{a['n_mon']} / {a['n_corr']}"),
            (f"запись {r['aid']}:SP = 5 мкрад по CA → Δорбиты против столбца отклика, max|Δ|", f"{r['dmax']:.1e} м "
             f"(Δx до {r['dx_max'] * 1e6:.1f} мкм)"),
            ("темп такта со сбором и публикацией (контур включён — меняются все уставки)", f"{q['ticks_per_s']:.0f} /с"),
            ("полных кадров орбиты у подписчика CA (публикация пропускает кадры, пока идёт прошлая)",
             f"{q['monitor_updates_per_s']:.0f} /с"),
            ("PV в кадре", str(q["pv_updates_per_tick"]))]
    return [table("A. Режим model: SynchrotronSim как IOC (Channel Access, caproto, 127.0.0.1)", ["величина", "значение"],
                  rows, [3, 1])]


def fig_twin(b):
    R = b["rows"]
    t = [q["tick"] for q in R]
    f = go.Figure()
    for i, (k, lab) in enumerate((("real_x", "настоящая машина: СКО орбиты x"), ("shadow_x", "shadow: модель − измерение"),
                                  ("twin_x", "twin: модель − измерение"))):
        f.add_trace(go.Scatter(x=t, y=[q[k] * 1e6 for q in R], mode="lines+markers", name=lab,
                               marker=dict(size=5, color=PAL[i]), line=dict(width=2, color=PAL[i]),
                               hovertemplate="%{y:.3f} мкм"))
    f.add_trace(go.Scatter(x=[t[0], t[-1]], y=[b["floor"]["x"] * 1e6] * 2, mode="lines",   # линия, не add_hline: у
                           name="предел: орбита вне пространства корректоров + шум",           # фигур на лог-оси y — log10
                           line=dict(dash="dot", color=PAL[5], width=1), hovertemplate="%{y:.3f} мкм"))
    f.add_vline(x=b["bump"]["tick"], line=dict(dash="dash", color=PAL[4], width=1), annotation_text="бамп оператора по CA")
    f.update_layout(title=f"B. Режимы shadow и twin: «настоящая» машина со скрытыми сдвигами квадруполей "
                          f"(σ {b['sigma'] * 1e6:.0f} мкм, шум BPM {b['noise'] * 1e6:.0f} мкм, свои контуры орбиты)",
                    xaxis_title="такт", yaxis_title="СКО, мкм", yaxis_type="log", **HOV, **LAY)
    out = [(f, 440)]
    f = go.Figure()
    f.add_trace(go.Scatter(x=t, y=[q["latency_s"] * 1e3 for q in R], mode="lines+markers", name="задержка CA",
                           marker=dict(size=5, color=PAL[3]), line=dict(width=1.5, color=PAL[3]),
                           hovertemplate="%{y:.0f} мс"))
    f.update_layout(title="Задержка распространения состояния источника к последователям по CA (все уставки и BPM)",
                    xaxis_title="такт", yaxis_title="мс", **HOV, **LAY)
    out.append((f, 320))
    k = b["kicks"]["x"]
    f = go.Figure()
    f.add_trace(go.Scatter(x=np.array(k["true"]) * 1e6, y=np.array(k["est"]) * 1e6, mode="markers", name="корректоры x",
                           marker=dict(size=6, color=PAL[0]),
                           hovertemplate="истинный %{x:.3f} мкрад<br>двойник %{y:.3f} мкрад<extra></extra>"))
    lo, hi = float(np.min(k["true"])) * 1e6, float(np.max(k["true"])) * 1e6
    f.add_trace(go.Scatter(x=[lo, hi], y=[lo, hi], mode="lines", name="y = x", line=dict(width=1, color=PAL[5]),
                           hoverinfo="skip"))
    f.update_layout(title=f"Эквивалентные удары двойника против истинных (скрытые сдвиги через матрицу отклика): "
                          f"отн. {k['rel']:.1e}, корреляция {k['corr']:.6f}",
                    xaxis_title="истинный, мкрад", yaxis_title="двойник, мкрад", hovermode="closest", **LAY)
    out.append((f, 420))
    return out


def fig_current(c):
    cv = c["curve"]
    f = go.Figure()
    f.add_trace(go.Scatter(x=cv["I"], y=cv["G"], mode="lines", name="таблица (PCHIP)", line=dict(width=2, color=PAL[0]),
                           hovertemplate="I = %{x:.1f} А<br>G = %{y:.3f} Тл/м<extra></extra>"))
    f.add_trace(go.Scatter(x=[q[0] for q in cv["check"]], y=[q[2] for q in cv["check"]], mode="markers",
                           name="прямой расчёт (граф с утечкой)", marker=dict(size=8, color=PAL[1], symbol="x"),
                           hovertemplate="I = %{x:.1f} А<br>G = %{y:.4f} Тл/м<extra></extra>"))
    lin = next((r for r in c["runs"].values() if r.get("i_design")), None)
    if lin:
        i_d = list(lin["i_design"].values())[0]
        f.add_vline(x=i_d, line=dict(dash="dot", color=PAL[5], width=1), annotation_text=f"проект {i_d:.1f} А")
    f.update_layout(title="Кривая возбуждения QP_L_1A_L498 (saturation_solve) — семейства QF8B/QF8D реш. 26",
                    xaxis_title="ток, А", yaxis_title="G, Тл/м", hovermode="closest", **LAY)
    out = [(f, 380)]
    f = go.Figure()
    for i, (k, r) in enumerate(c["runs"].items()):
        lab = k if k.startswith("нет") else f"калибровка {k}" + (f" (передача {list(r['gain'].values())[0]:.3f})"
                                                                   if r.get("gain") else "")
        f.add_trace(go.Scatter(x=list(range(1, len(r["err"]) + 1)), y=r["err"], mode="lines+markers", name=lab,
                               marker=dict(size=6, color=PAL[i]), line=dict(width=2, color=PAL[i]),
                               hovertemplate="%{y:.2e}"))
    f.update_layout(title="C. Контур тюна (цель Δν = +0,004 / −0,004) с QF8 на токах: max|ν − цель| по тактам",
                    xaxis_title="такт", yaxis_title="max|ν − цель|", yaxis_type="log", **HOV, **LAY)
    out.append((f, 400))
    rows = [(f"{q[0]:.1f}", f"{q[1]:.4f}", f"{q[2]:.4f}", f"{(q[1] / q[2] - 1) if q[2] else 0:+.1e}") for q in cv["check"]]
    out.append(table(f"Таблица кривой против прямого расчёта ({len(cv['I'])} узлов, построение {cv['seconds']:.0f} с)",
                     ["I, А", "G таблица", "G прямой", "отн."], rows))
    return out


def fig_env(d):
    rows = [("СКО орбиты x до", f"{d['x0'] * 1e6:.4f} мкм"), ("после Нелдера–Мида через CA", f"{d['found'] * 1e6:.4f} мкм"),
            ("МНК-оптимум по тем же двум корректорам", f"{d['lsq'] * 1e6:.4f} мкм"),
            ("уставки: найдено / МНК, мкрад", f"{', '.join(f'{v * 1e6:.3f}' for v in d['theta'])} / "
                                              f"{', '.join(f'{v * 1e6:.3f}' for v in d['theta_lsq'])}"),
            ("оценок / время", f"{d['n_eval']} / {d['seconds']:.1f} с")]
    return [table("D. Среда CAEnvironment (в духе Badger): оптимизатор видит машину только через PV", ["величина", "значение"],
                  rows, [2, 2])]


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    p = os.path.join(OUT, "check.json")
    if not os.path.exists(p):
        raise SystemExit("нет итогов — запустите gateway_check.py")
    with open(p, encoding="utf-8") as f:
        d = json.load(f)
    fs = fig_model(d["model"]) + fig_twin(d["twin"]) + fig_current(d["current"]) + fig_env(d["env"])
    os.makedirs(HTML, exist_ok=True)
    q = os.path.join(HTML, "gateway.html")
    html = ta._assemble(26, "шлюз", "SynchrotronSim — шлюз в пультовую (EPICS CA)",
                        "инструмент 11: soft-IOC caproto, режимы model / shadow / twin, токи с насыщением в Arbiter", fs)
    with open(q, "w", encoding="utf-8") as f:
        f.write(html)
    print(f"→ {q}")


if __name__ == "__main__":
    main()
