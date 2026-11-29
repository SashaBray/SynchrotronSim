# -*- coding: utf-8 -*-
"""HTML-отчёт инструмента 10: кик-карты ИД (kickmap_check.py). Значения под курсором.

    py -3.14 kickmap_report.py      # → workspace/results/html/kickmap.html
"""
import json
import math
import os
import sys

import numpy as np
import plotly.graph_objects as go

import traj_analyzer as ta
from synchrotronsim import kickmap as kmp

OUT = os.path.join("workspace", "results", "kickmap")
HTML = os.path.join("workspace", "results", "html")
PAL = ["#2a6fdb", "#e0612c", "#2e9e5b", "#b04fc4", "#c9a227", "#5a6a7a"]
HOV = dict(hovermode="closest")
OFF = "ИД выключены"


def g(v, fmt="{:.4g}"):
    return "—" if v is None or (isinstance(v, float) and not math.isfinite(v)) else fmt.format(v)


def table(title, head, rows, widths=None):
    cols = [list(c) for c in zip(*rows)] if rows else [[] for _ in head]
    f = go.Figure(go.Table(columnwidth=widths or [1] * len(head), header=dict(values=head, align="left"),
                           cells=dict(values=cols, align="left", height=24)))
    f.update_layout(title=title, margin=dict(l=10, r=10, t=40, b=10))
    return f, 110 + 26 * max(1, len(rows))


def fig_validate(v):
    rows = [("численный интеграл Эллома (6000 шагов) против аналитики, max|ΔK|/max|K|",
             f"Kx {g(v['elleaume_numeric']['dkx'], '{:.1e}')}, Ky {g(v['elleaume_numeric']['dky'], '{:.1e}')}"),
            ("RADIA: запись и чтение, max|ΔK|, Т²·м²", g(v["radia_roundtrip"], "{:.1e}"))]
    for p in v.get("pyat") or []:
        rows.append((f"эталон прохода против pyAT IdTablePass, nslice = {p['nslice']}, max|Δ| x, px, y, py",
                     g(p["dmax"], "{:.1e}")))
    kp = v["kernel_parity"]
    for p in kp["rows"]:
        rows.append((f"элемент ядра KMAP ({kp['dev']}, Сибирь) против эталона, nslice = {p['nslice']} (удар "
                     f"{p['kick']:.2e} рад)", g(p["dmax"], "{:.1e}")))
    out = [table("Сверки: карта CPMU18 (B0 = 1,1 Тл, λ = 18 мм, 30 периодов, kx = 28 1/м), формат, pyAT, ядро",
                 ["проверка", "расхождение"], rows, [3, 1])]
    rows = [(f"({r['x'] * 1e3:+.1f}; {r['y'] * 1e3:+.1f})", g(r["kx_track"], "{:+.6e}"), g(r["kx_map"], "{:+.6e}"),
             g(r["ky_track"], "{:+.6e}"), g(r["ky_map"], "{:+.6e}")) for r in v["field_tracking"]]
    out.append(table("Прямой трекинг RK4 через 3D-поле (12000 шагов) против карты: удар × (Bρ)², Т²·м²",
                     ["(x; y), мм", "Kx трекинг", "Kx карта", "Ky трекинг", "Ky карта"], rows, [1, 1, 1, 1, 1]))
    return out


def fig_study(st):
    cases = [k for k in st if k != "estimate"]
    rows = []
    for k in cases:
        c = st[k]
        a = c["adts"]
        b = c.get("beat_vs_poles")
        rows.append((k, g(c["nu"][0], "{:.6f}"), g(c["nu"][1], "{:.6f}"), g(c["xi"][0], "{:+.4f}"),
                     g(c["xi"][1], "{:+.4f}"), g(a["dnux/dJx"], "{:.0f}"), g(a["dnux/dJy"], "{:.0f}"),
                     g(a["dnuy/dJy"], "{:.0f}"), "—" if not b else f"{b[0]:.1e} / {b[1]:.1e}",
                     g(c["ms_per_turn"], "{:.2f}")))
    out = [table("СИЛА-26, 6 ГэВ, 38 ИД: полюса жёсткого края против кик-карт (тот же ∫B²dz)",
                 ["модель ИД", "νx", "νy", "ξx", "ξy", "dνx/dJx", "dνx/dJy", "dνy/dJy", "max|Δβ/β| x / y к полюсам",
                  "мс/оборот (8 частиц)"], rows, [2.2, 1, 1, 0.8, 0.8, 0.8, 0.8, 0.8, 1.3, 0.8])]
    if OFF in st:
        o = st[OFF]
        e = st.get("estimate", {})
        rows = []
        for k in cases:
            if k.startswith(OFF):
                continue
            e2 = "грань 2-го порядка" in k                              # эталон «выключены» с той же гранью
            o = st.get(OFF + ", грань 2-го порядка") if e2 else st[OFF]
            if o is None:
                continue
            c = st[k]
            rows.append((k, g(c["nu"][1] - o["nu"][1], "{:+.6f}"), g(c["xi"][1] - o["xi"][1], "{:+.4f}"),
                         g(c["adts"]["dnuy/dJy"] - o["adts"]["dnuy/dJy"], "{:+.0f}"),
                         g(c["adts"]["dnux/dJx"] - o["adts"]["dnux/dJx"], "{:+.1f}")))
        if e:
            rows.append(("оценка по βy в центрах ИД (прямые члены)", g(e["dnuy"], "{:+.6f}"), g(e["dxiy_direct"], "{:+.4f}"),
                         f"{e['dnuy_dJy_intrinsic']:+.0f} (собств. ch)", "—"))
        out.append(table("Вклад ИД (модель − «ИД выключены»): Δνy, Δξy, ΔADTS, 1/м",
                         ["модель ИД", "Δνy", "Δξy", "Δ dνy/dJy", "Δ dνx/dJx"], rows, [2.4, 1, 1, 1.2, 1]))
    f = go.Figure()
    for i, k in enumerate(cases):
        R = [q for q in st[k]["tbt"] if q["plane"] == "y"]
        f.add_trace(go.Scatter(x=[q["Jy"] * 1e9 for q in R], y=[q["nuy"] for q in R], mode="lines+markers", name=k,
                               marker=dict(size=6, color=PAL[i % len(PAL)]), line=dict(width=1.5, color=PAL[i % len(PAL)]),
                               hovertemplate="Jy = %{x:.3f} нм<br>νy = %{y:.7f}<extra>" + k + "</extra>"))
    f.update_layout(title="Сдвиг νy с вертикальным действием (пооборотные данные, 1024 оборота)",
                    xaxis_title="Jy, нм", yaxis_title="дробная νy", **HOV, margin=dict(l=70, r=20, t=50, b=50))
    out.append((f, 420))
    return out


def fig_maps(st):
    """Профили удара карты: Δy′(y) при x = 0 (естественная фокусировка + ch) и Δx′(x) при y = 1 мм (спад kx)."""
    mp = next((st[k]["maps"] for k in st if k != "estimate" and st[k].get("maps")), None)
    if not mp:
        return []
    m = mp[0]
    b = kmp.brho(6000.0)
    y = np.linspace(-3e-3, 3e-3, 121)
    f = go.Figure()
    for i, kx in enumerate((0.0, 28.0)):
        km = kmp.planar_undulator(m["B0"], 0.018, m["L"], np.array([-1e-3, 0.0, 1e-3]), y, kx=kx)
        lin = -m["L"] * m["B0"] ** 2 / 2 * y
        f.add_trace(go.Scatter(x=y * 1e3, y=(km.ky[:, 1] - lin) / b ** 2 * 1e9, mode="lines", name=f"kx = {kx:g} 1/м",
                               line=dict(width=2, color=PAL[i]),
                               hovertemplate="y = %{x:.2f} мм<br>нелинейная часть Δy′ = %{y:.3f} нрад<extra></extra>"))
    f.update_layout(title=f"Нелинейная часть вертикального удара карты (за вычетом −∫B²dz·y/(Bρ)²), B0 = {m['B0']:.3f} Тл",
                    xaxis_title="y, мм", yaxis_title="Δy′ − линейная, нрад", **HOV, margin=dict(l=70, r=20, t=50, b=50))
    out = [(f, 360)]
    x = np.linspace(-10e-3, 10e-3, 121)
    f = go.Figure()
    for i, yy in enumerate((0.0, 1e-3)):
        km = kmp.planar_undulator(m["B0"], 0.018, m["L"], x, np.array([yy - 1e-4, yy, yy + 1e-4]), kx=28.0)
        f.add_trace(go.Scatter(x=x * 1e3, y=km.kx[1] / b ** 2 * 1e9, mode="lines", name=f"y = {yy * 1e3:g} мм",
                               line=dict(width=2, color=PAL[i + 2]),
                               hovertemplate="x = %{x:.2f} мм<br>Δx′ = %{y:.3f} нрад<extra></extra>"))
    f.update_layout(title="Горизонтальный удар карты со спадом поля kx = 28 1/м (дефокусировка ∝ kx²)",
                    xaxis_title="x, мм", yaxis_title="Δx′, нрад", **HOV, margin=dict(l=70, r=20, t=50, b=50))
    out.append((f, 360))
    return out


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    p = os.path.join(OUT, "check.json")
    if not os.path.exists(p):
        raise SystemExit("нет итогов — запустите kickmap_check.py")
    with open(p, encoding="utf-8") as f:
        d = json.load(f)
    fs = fig_validate(d["validate"]) + fig_study(d["study"]) + fig_maps(d["study"])
    os.makedirs(HTML, exist_ok=True)
    q = os.path.join(HTML, "kickmap.html")
    html = ta._assemble(26, "кик-карты", "SynchrotronSim — кик-карты вставных устройств",
                        "инструмент 10: модель Эллома, формат RADIA, элемент ядра KMAP", fs)
    with open(q, "w", encoding="utf-8") as f:
        f.write(html)
    print(f"→ {q}")


if __name__ == "__main__":
    main()
