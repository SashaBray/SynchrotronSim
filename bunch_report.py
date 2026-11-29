# -*- coding: utf-8 -*-
"""HTML-отчёт инструмента 8: IBS и двойная ВЧ на реш. 26 (bunch_ibs.py). Значения под курсором.

    py -3.14 bunch_report.py        # → workspace/results/html/bunch_sila26.html
"""
import argparse
import json
import math
import os
import sys

import numpy as np
import plotly.graph_objects as go

import traj_analyzer as ta

OUT = os.path.join("workspace", "results", "bunch")
HTML = os.path.join("workspace", "results", "html")
PAL = ["#2a6fdb", "#e0612c", "#2e9e5b", "#b04fc4", "#c9a227", "#5a6a7a", "#d43d6b", "#1f9aa5"]
HOV = dict(hovermode="closest")
C = 299792458.0
MODE = {"single": "одна ВЧ", "active": "активный 3-й гармоники (плоский потенциал)",
        "passive": "пассивный 3-й гармоники", "passive_nc": "пассивный НП (Rs 16 МОм, Q 31·10³, Δf 36 кГц)",
        "passive_sc": "пассивный СП (Rs 10 ГОм, Q 2·10⁸, Δf 4,17 кГц)"}


def load(name):
    p = os.path.join(OUT, f"{name}.json")
    if not os.path.exists(p):
        return None
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def g(v, fmt="{:.4g}"):
    return "—" if v is None or (isinstance(v, float) and not math.isfinite(v)) else fmt.format(v)


def table(title, head, rows, widths=None):
    cols = [list(c) for c in zip(*rows)] if rows else [[] for _ in head]
    f = go.Figure(go.Table(columnwidth=widths or [1] * len(head), header=dict(values=head, align="left"),
                           cells=dict(values=cols, align="left", height=24)))
    f.update_layout(title=title, margin=dict(l=10, r=10, t=40, b=10))
    return f, 110 + 26 * max(1, len(rows))


def figs_validate(d):
    out = []
    r = d["rates"]
    out.append(table("IBS, скорости роста эмиттансов при 1 нКл, κ = 0,1 (twiss elegant sila2026): Б–М ≡ Нагайцев, "
                     "elegant — тот же Б–М со своим логарифмом",
                     ["", "g_x, 1/с", "g_y, 1/с", "g_p, 1/с"],
                     [("Б–М, log = 1", *[g(v, "{:.5g}") for v in r["bm"]]),
                      ("Нагайцев, log = 1", *[g(v, "{:.5g}") for v in r["nagaitsev"]]),
                      ("elegant ibsEmittance", *[g(v, "{:.5g}") for v in r["elegant"]]),
                      ("elegant / Б–М", *[g(a / b, "{:.3f}") for a, b in zip(r["elegant"], r["bm"])])],
                     [1.6, 1, 1, 1]))
    out.append(table("Кулоновский логарифм", ["что", "значение"],
                     [("max|Б–М/Нагайцев − 1|", g(r["bm_vs_nag"], "{:.1e}")),
                      ("локальный логарифм elegant (из его локальных скоростей)", f"{r['el_log_x'][0]:.2f} … {r['el_log_x'][1]:.2f}"),
                      ("его различие между плоскостями x и z в каждой точке", g(r["el_log_xz"], "{:.1e}")),
                      ("наш ⟨log⟩ = ⟨ln(min(σx,σy)·γθx/λC)⟩", g(r["our_log"], "{:.2f}"))], [3, 1]))
    rows = []
    for e in d["equilibrium"]:
        el, a, b = e["el"], e["our_ellog"], e["our"]
        rows.append((g(e["coupling"], "{:g}"), g(e["charge_nc"], "{:g}"), g(el["ex"] * 1e12, "{:.3f}"),
                     g(a["ex"] * 1e12, "{:.3f}"), g((a["ex"] / el["ex"] - 1) * 100, "{:+.2f} %"),
                     g(b["ex"] * 1e12, "{:.3f}"), g((b["ex"] / el["ex"] - 1) * 100, "{:+.2f} %"),
                     g(el["sp"] * 1e3, "{:.4f}"), g(a["sp"] * 1e3, "{:.4f}"), g(el["ss"] * 1e3, "{:.3f}"),
                     g(a["ss"] * 1e3, "{:.3f}")))
    out.append(table("Равновесие IBS против elegant ibsEmittance (одна ВЧ 8 МВ): εx, пм; σδ, 10⁻³; σz, мм",
                     ["κ", "q, нКл", "εx elegant", "εx наш (лог elegant)", "откл.", "εx наш (свой лог)", "откл.",
                      "σδ elegant", "σδ наш", "σz elegant", "σz наш"], rows,
                     [0.5, 0.6, 0.9, 1.1, 0.7, 1.1, 0.7, 0.8, 0.8, 0.8, 0.8]))
    hs = d["haissinski"]
    out.append(table("Хаиссински против elegant haissinski (twiss sila2026, 8 МВ)",
                     ["режим", "σz elegant, мм", "σz наш, мм", "откл.", "max|Δρ|/max ρ"],
                     [(k, g(v["el_sigma_z"] * 1e3, "{:.4f}"), g(v["our_sigma_z"] * 1e3, "{:.4f}"),
                       g(v["rel"] * 100, "{:+.3f} %"), g(v["prof"], "{:.1e}")) for k, v in hs.items()],
                     [1.5, 1, 1, 0.8, 1]))
    v = hs.get("плоский потенциал")
    if v:
        f = go.Figure()
        t = np.asarray(v["t"]) * 1e12
        f.add_trace(go.Scatter(x=t, y=v["rho_el"], mode="lines", name="elegant haissinski",
                               line=dict(color=PAL[1], width=4), opacity=0.5, hoverinfo="skip"))
        f.add_trace(go.Scatter(x=t, y=v["rho"], mode="lines", name="dualrf.solve", line=dict(color=PAL[0], width=1.5),
                               hovertemplate="t = %{x:.1f} пс<br>ρ = %{y:.4g} 1/с<extra></extra>"))
        f.update_layout(title="Плоский потенциал: профиль сгустка", xaxis_title="t, пс (запаздывание)",
                        yaxis_title="ρ, 1/с", xaxis_range=[-250, 250], **HOV, margin=dict(l=60, r=20, t=50, b=50))
        out.append((f, 360))
    k = d.get("kernel_nus")
    if k:
        out.append(table(f"Ядро с гармоническим резонатором (реш. 26, плоский потенциал при U0 = 0, без излучения): "
                         f"ν_s 6D-трекинга ({k['turns']} об.) против потенциала dualrf",
                         ["амплитуда, мм", "ν_s трекинг", "ν_s потенциал", "откл."],
                         [(g(a * 1e3, "{:.0f}"), g(x, "{:.6f}"), g(y, "{:.6f}"), g((x / y - 1) * 100, "{:+.2f} %"))
                          for a, x, y in zip(k["amps_m"], k["nus_track"], k["nus_potential"])], [1, 1, 1, 1]))
    lt = d.get("long_track")
    if lt:
        out.append(table("Продольный макрочастичный трекинг (10⁵ частиц, затухание + квантовый шум) против Хаиссински",
                         ["режим", "σz Хаиссински, мм", "σz трекинг, мм", "откл.", "max|Δρ|/max ρ", "σδ трекинг"],
                         [(nm, g(v["sigma_sol"] * 1e3, "{:.3f}"), g(v["sigma_track"] * 1e3, "{:.3f}"),
                           g(v["rel"] * 100, "{:+.2f} %"), g(v["prof"], "{:.3f}"), g(v["sigma_delta_track"], "{:.4e}"))
                          for nm, v in lt.items()], [2, 1, 1, 0.7, 1, 1]))
        f = go.Figure()
        for i, (nm, v) in enumerate(lt.items()):
            f.add_trace(go.Scatter(x=np.asarray(v["t"]) * 1e12, y=v["rho"], mode="lines", name=f"{nm} — Хаиссински",
                                   line=dict(color=PAL[i], width=1.5), hoverinfo="skip"))
            f.add_trace(go.Scatter(x=np.asarray(v["t_tr"])[::4] * 1e12, y=np.asarray(v["rho_tr"])[::4], mode="markers",
                                   name=f"{nm} — трекинг", marker=dict(color=PAL[i], size=4),
                                   hovertemplate="t = %{x:.1f} пс<br>ρ = %{y:.4g}<extra>" + nm + "</extra>"))
        f.update_layout(title="Профили: трекинг (точки) и Хаиссински (линии)", xaxis_title="t, пс", yaxis_title="ρ, 1/с",
                        xaxis_range=[-200, 200], **HOV, margin=dict(l=60, r=20, t=50, b=50))
        out.append((f, 400))
    return out


def figs_scan(d):
    rows = [r for r in d["rows"] if "error" not in r]
    keys = sorted({(r["Rs"], r.get("Q", 31000.0)) for r in rows})
    out = []
    for qty, ttl, unit, sc in (("eff_lengthening", "удлинение по плотности σ_eff/σ_eff0 (видят Тушек и IBS)", "", 1.0),
                               ("lengthening", "удлинение по СКО σz/σz0", "", 1.0),
                               ("Vh", "амплитуда напряжения резонатора", ", МВ", 1.0),
                               ("loss_kev", "потери в резонаторе на частицу", ", кэВ/оборот", 1.0)):
        f = go.Figure()
        for i, (Rs, Q) in enumerate(keys):
            rr = sorted([r for r in rows if r["Rs"] == Rs and r.get("Q", 31000.0) == Q], key=lambda r: r["df"])
            lab = f"Rs {Rs/1e6:g} МОм, Q {Q:.0e}"
            ok = [r for r in rr if r["converged"]]
            f.add_trace(go.Scatter(x=[r["df"] / 1e3 for r in ok], y=[r.get(qty, float("nan")) * sc for r in ok],
                                   mode="markers+lines", name=lab, line=dict(width=1),
                                   marker=dict(size=[7 if r.get("n_peaks", 1) <= 1 else 10 for r in ok],
                                               symbol=["circle" if r.get("n_peaks", 1) <= 1 else "x" for r in ok],
                                               color=PAL[i % len(PAL)]),
                                   customdata=[r.get("n_peaks", 1) for r in ok],
                                   hovertemplate="Δf = %{x:.2f} кГц<br>%{y:.4g}<br>горбов %{customdata}<extra>" + lab + "</extra>"))
        if qty == "Vh":
            fl = d["flat"]["Vh"]
            f.add_hline(y=fl, line=dict(color="#888", dash="dot"), annotation_text=f"плоский потенциал {fl:.2f} МВ")
        f.update_layout(title=f"Пассивный 3-й гармоники, {d['current']*1e3:.0f} мА: {ttl} (× — двугорбый профиль)",
                        xaxis_title="расстройка Δf, кГц", yaxis_title=ttl + unit, xaxis_type="log", **HOV,
                        margin=dict(l=60, r=20, t=50, b=50))
        out.append((f, 380))
    nc = [r for r in d["rows"] if "error" in r or not r.get("converged", True)]
    if nc:
        out.append(table("Нет самосогласованного решения (итерация не сошлась — режим перерастяжения/неустойчивости)",
                         ["Rs, МОм", "Q", "Δf, кГц"],
                         [(g(r["Rs"] / 1e6, "{:g}"), g(r.get("Q", 31000.0), "{:.0e}"), g(r["df"] / 1e3, "{:.1f}")) for r in nc],
                         [1, 1, 1]))
    return out


def figs_sila(d):
    out = []
    P = d["params"]
    cv = d["curves"]
    for qty, ttl, sc, unit in (("ex", "εx", 1e12, "пм"), ("sp", "σδ", 1e3, "10⁻³"), ("ss", "σz", 1e3, "мм")):
        f = go.Figure()
        for i, mode in enumerate(("single", "active")):
            rr = cv.get(mode, [])
            f.add_trace(go.Scatter(x=[r["Ib_ma"] for r in rr], y=[r[qty] * sc for r in rr], mode="markers+lines",
                                   name=MODE[mode], marker=dict(size=8, color=PAL[i]), line=dict(width=1),
                                   hovertemplate="I_b = %{x:.3f} мА<br>" + ttl + " = %{y:.4g} " + unit + "<extra></extra>"))
        f.add_vline(x=P["current_total"] / P["nb"] * 1e3, line=dict(color="#888", dash="dot"),
                    annotation_text=f"{P['current_total']*1e3:.0f} мА / {P['nb']}")
        f.update_layout(title=f"Реш. 26, IBS (κ = {P['coupling']:g}): {ttl} от тока сгустка", xaxis_type="log",
                        xaxis_title="ток сгустка, мА", yaxis_title=f"{ttl}, {unit}", **HOV, margin=dict(l=60, r=20, t=50, b=50))
        out.append((f, 360))
    rows = []
    for mode in ("single", "active", "passive_nc", "passive_sc"):
        q = d["design"].get(mode)
        if not q:
            continue
        rows.append((MODE[mode], g(q["ex"] * 1e12, "{:.2f}"), g(q["ex_noibs"] * 1e12, "{:.2f}"), g(q["sp"] * 1e3, "{:.4f}"),
                     g(q["ss"] * 1e3, "{:.2f}"), g(q.get("ss_rms", float("nan")) * 1e3, "{:.2f}"),
                     g(q["delta_acc"] * 100, "{:.2f} %"), g(q["touschek_h"], "{:.2f}"),
                     g(q["touschek_h"] / d["design"]["single"]["touschek_h"], "×{:.2f}"), g(q.get("P_hc_kw", 0.0), "{:.1f}")))
    out.append(table(f"Проектный режим {P['current_total']*1e3:.0f} мА, равномерно {P['nb']} сгустков, κ = {P['coupling']:g}; "
                     f"ЛИМА Тушека — трекингом ядра (ячейка, периодически), ограничена ВЧ-ямой режима",
                     ["ВЧ", "εx, пм", "εx без IBS", "σδ, 10⁻³", "σz эфф., мм", "σz СКО, мм", "δ_ВЧ", "Тушек, ч", "к одной ВЧ",
                      "P резонатора, кВт"],
                     rows, [2.6, 0.7, 0.8, 0.7, 0.7, 0.7, 0.6, 0.7, 0.7, 0.8]))
    f = go.Figure()
    for i, mode in enumerate(("single", "active", "passive_nc", "passive_sc")):
        q = d["design"].get(mode)
        if q:
            f.add_trace(go.Scatter(x=np.asarray(q["t"]) * C * 1e3, y=np.asarray(q["rho"]) / C / 1e3, mode="lines",
                                   name=MODE[mode], line=dict(color=PAL[i], width=1.5),
                                   hovertemplate="z = %{x:.2f} мм<br>ρ = %{y:.4g} 1/мм<extra></extra>"))
    f.update_layout(title="Профили сгустка в проектном режиме (с IBS)", xaxis_title="c·t, мм", yaxis_title="ρ, 1/мм",
                    xaxis_range=[-60, 60], **HOV, margin=dict(l=60, r=20, t=50, b=50))
    out.append((f, 380))
    return out


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser(description="HTML-отчёт bunch_ibs.py")
    ap.add_argument("--out", default=os.path.join(HTML, "bunch_sila26.html"))
    a = ap.parse_args()
    figs = []
    for name, fn in (("validate", figs_validate), ("sila26", figs_sila), ("scan", figs_scan)):
        d = load(name)
        if d:
            figs += fn(d)
    if not figs:
        raise SystemExit(f"нет итогов в {OUT} — запустите bunch_ibs.py")
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    html = ta._assemble(26, "IBS", "SynchrotronSim — IBS и двойная ВЧ, решётка 26",
                        "инструмент 8: Бьоркен–Мтингва/Нагайцев, Хаиссински с гармоническим резонатором, Тушек", figs)
    with open(a.out, "w", encoding="utf-8") as f:
        f.write(html)
    print(f"→ {a.out}")


if __name__ == "__main__":
    main()
