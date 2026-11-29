# -*- coding: utf-8 -*-
"""HTML-отчёт инструмента 6: собственные RDT, связанная оптика и коррекция связи/вертикальной дисперсии
(coupling_correct.py). Значения под курсором.

    py -3.14 coupling_report.py          # все найденные итоги workspace/results/coupling → html/coupling_sila26.html
"""
import argparse
import glob
import json
import math
import os
import sys

import numpy as np
import plotly.graph_objects as go

import traj_analyzer as ta

ROOT = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(ROOT, "workspace", "results", "coupling")
HTML = os.path.join(ROOT, "workspace", "results", "html")
PAL = ["#2a6fdb", "#e0612c", "#2e9e5b", "#b04fc4", "#c9a227", "#5a6a7a", "#d43d6b", "#1f9aa5"]
HOV = dict(hovermode="closest")
MEAS_ORDER = [("roll100", "крен BPM 100 мкрад"), ("roll300", "крен BPM 300 мкрад"), ("eta10", "шум ηy 10 мкм"),
              ("eta30", "шум ηy 30 мкм"), ("eta100", "шум ηy 100 мкм"), ("f1e-3", "шум RDT 10⁻³"),
              ("real", "крен 100 мкрад + шум ηy 10 мкм + RDT 10⁻³")]
KNOB_SETS = [("meas_", "f0.5_methods", "120 корректоров (обмотки c1…c4)"), ("measq_", "f0.5_quad", "322 квадруполя")]


def load(name):
    p = os.path.join(OUT, name if name.endswith(".json") else f"{name}.json")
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


def cx(v):
    return complex(*v) if v is not None else None


# ---------------------------------------------------------------- сверки
def figs_validate(d):
    out = []
    rows = []
    for r in d["siberia"]:
        for k in ("f1001", "f1010"):
            e, f1, t = cx(r[k]["exact"]), cx(r[k]["first"]), cx(r[k]["tbt"])
            rows.append((f"×{r['scale']:g}", k, g(abs(e), "{:.5f}"), g(abs(t) if t else None, "{:.5f}"),
                         g(abs(t - e) / abs(e) if t else None, "{:.1e}"), g(abs(f1), "{:.5f}"),
                         g(abs(f1 - e) / abs(e), "{:.1e}"), g(r["cminus"], "{:.2e}"), g(r["et_ripken"], "{:.1e}")))
    out.append(table("Сибирь + 3 скью-градиента × масштаб: RDT связи — моды, пооборотные данные, 1-й порядок",
                     ["скью", "RDT", "|f| моды (точно)", "|f| TbT", "|TbT − точно|/|f|", "|f| 1-й порядок",
                      "|1-й − точно|/|f|", "|C−| 1-й пор.", "max|γ²βa/βIx − 1|"], rows,
                     [0.6, 0.6, 1, 1, 1.1, 1, 1.1, 0.9, 1.1]))
    L = d.get("lat26") or {}
    if L:
        f = go.Figure()
        f.add_trace(go.Scatter(x=L["s"], y=L["exact1001"], mode="markers", name="|f1001| — моды (точно)",
                               marker=dict(size=5, color=PAL[0]),
                               hovertemplate="s = %{x:.2f} м<br>|f1001| = %{y:.5f}<extra>моды</extra>"))
        f.add_trace(go.Scatter(x=L["s"], y=L["first1001"], mode="markers", name="|f1001| — первый порядок (rdt)",
                               marker=dict(size=3, color=PAL[1], symbol="x"),
                               hovertemplate="s = %{x:.2f} м<br>|f1001| = %{y:.5f}<extra>1-й порядок</extra>"))
        f.update_layout(title=f"Реш. 26 + 20 случайных скью-градиентов: |f1001| в {L['n_bpm']} BPM",
                        xaxis_title="s, м", yaxis_title="|f1001|", **HOV, margin=dict(l=60, r=20, t=50, b=50))
        out.append((f, 380))
        out.append(table("Реш. 26 + 20 скью (σ 2·10⁻³ м⁻²): первый порядок против мод в 400 BPM",
                         ["max|1-й − моды|/max|f| (f1001)", "то же (f1010)", "моды (вся оптика), с", "1-й порядок, с"],
                         [(g(L["rel1001"], "{:.1e}"), g(L["rel1010"], "{:.1e}"), g(L["t_modes"], "{:.2f}"),
                           g(L["t_first"], "{:.2f}"))], [1, 1, 1, 1]))
    rows = []
    for k, nm in (("siberia", "Сибирь (секступоли выкл.)"), ("lat26", "реш. 26")):
        x = d["xi"].get(k)
        if x:
            rows.append((nm, g(x["first"][0], "{:+.3f}"), g(x["tracking"][0], "{:+.3f}"),
                         g((x["first"][0] / x["tracking"][0] - 1) * 100, "{:+.1f} %"),
                         g(x["first"][1], "{:+.3f}"), g(x["tracking"][1], "{:+.3f}"),
                         g((x["first"][1] / x["tracking"][1] - 1) * 100, "{:+.1f} %")))
    out.append(table("Хроматичность первого порядка (ξ¹ = −h11001/π, −h00111/π) против трекинга ν(δ)",
                     ["решётка", "ξx 1-й пор.", "ξx трекинг", "отл.", "ξy 1-й пор.", "ξy трекинг", "отл."], rows,
                     [1.4, 1, 1, 0.8, 1, 1, 0.8]))
    G = d.get("geom") or {}
    if G:
        rows = []
        for k in ("f3000", "f1200", "f1020", "f1002"):
            tb = G["tbt"].get(k, [])
            rows.append((k, *[g(v, "{:.4f}") for v in tb], g(G["model"][k], "{:.4f}"),
                         g((tb[0] / G["model"][k] - 1) * 100 if tb else None, "{:+.1f} %")))
        out.append(table("Геометрические RDT реш. 26: линии пооборотного спектра (excite rdt) против узлов rdt.py",
                         ["RDT"] + [f"|f| TbT x={a[0]} y={a[1]} мм" for a in G["amps"]] + ["|f| модель (узлы)",
                                                                                         "TbT(мин.) / модель − 1"],
                         rows, [0.7] + [1.1] * len(G["amps"]) + [1.1, 1]))
    return out


# ---------------------------------------------------------------- ансамбли
def _ok(rows):
    return [r for r in rows if "error" not in r]


def _methods(d):
    return d["args"]["methods"].split(",")


def figs_ensemble(d, title):
    out = []
    rows = _ok(d["rows"])
    meths = _methods(d)
    f = go.Figure()
    seeds = [r["seed"] for r in rows]
    f.add_trace(go.Scatter(x=seeds, y=[r["base"]["ey"] * 1e12 for r in rows], mode="markers", name="до коррекции",
                           marker=dict(size=9, color="#444", symbol="diamond"),
                           hovertemplate="машина %{x}<br>εy = %{y:.4f} пм<extra>до</extra>"))
    for i, m in enumerate(meths):
        f.add_trace(go.Scatter(x=seeds, y=[r[m]["ey"] * 1e12 for r in rows], mode="markers", name=m,
                               marker=dict(size=7, color=PAL[i % len(PAL)]),
                               hovertemplate="машина %{x}<br>εy = %{y:.4f} пм<extra>" + m + "</extra>"))
    f.update_layout(title=f"{title}: собственный εy (Чао) по машинам", xaxis_title="машина (seed)",
                    yaxis_title="εy, пм", yaxis_type="log", **HOV, margin=dict(l=60, r=20, t=50, b=50))
    out.append((f, 420))
    med = lambda a: float(np.median(a)) if len(a) else float("nan")
    tr = [("до коррекции", med([r["base"]["ey"] for r in rows]), med([r["base"]["ex"] for r in rows]),
           med([r["base"]["f1001_rms"] for r in rows]), med([r["base"]["f1010_rms"] for r in rows]),
           med([r["base"]["etay_rms"] for r in rows]), None, None)]
    for m in meths:
        tr.append((m, med([r[m]["ey"] for r in rows]), med([r[m]["ex"] for r in rows]),
                   med([r[m]["f1001_rms"] for r in rows]), med([r[m]["f1010_rms"] for r in rows]),
                   med([r[m]["etay_rms"] for r in rows]), med([r[m]["ksL_rms"] for r in rows]),
                   max(r[m]["ksL_max"] for r in rows)))
    base = tr[0][1]
    trows = [(nm, g(ey * 1e12, "{:.4f}"), g(ey / ex * 100, "{:.3f} %"), g(base / ey, "×{:.1f}") if nm != "до коррекции" else "—",
              g(f1, "{:.2e}"), g(f2, "{:.2e}"), g(et * 1e3, "{:.3f}"), g(kr, "{:.2e}"), g(kmx, "{:.2e}"))
             for nm, ey, ex, f1, f2, et, kr, kmx in tr]
    err = [r for r in d["rows"] if "error" in r]
    out.append(table(f"{title}: медианы по {len(rows)} машинам" + (f" (ещё {len(err)} — без орбиты/неустойчивы)" if err else ""),
                     ["метод", "εy, пм", "κ = εy/εx", "εy до / после", "СКО |f1001| в BPM", "СКО |f1010|",
                      "СКО ηy в BPM, мм", "СКО ks·L, 1/м", "max |ks·L|, 1/м"], trows,
                     [1.2, 0.8, 0.8, 0.8, 1, 0.9, 1, 0.9, 0.9]))
    return out


def figs_weight(d, label=""):
    rows = _ok(d["rows"])
    pts = []
    for m in _methods(d):
        if m.startswith("rdt+eta"):
            w = float(m.split("@")[1]) if "@" in m else float(d["args"]["w_eta"])
            pts.append((w, float(np.median([r[m]["ey"] for r in rows])),
                        float(np.median([r[m]["etay_rms"] for r in rows])),
                        float(np.median([r[m]["f1001_rms"] for r in rows]))))
    if not pts:
        return []
    pts.sort()
    f = go.Figure()
    f.add_trace(go.Scatter(x=[p[0] for p in pts], y=[p[1] * 1e12 for p in pts], mode="markers+lines", name="εy (медиана)",
                           marker=dict(size=9, color=PAL[0]), line=dict(width=1),
                           customdata=[[p[2] * 1e3, p[3]] for p in pts],
                           hovertemplate="w = %{x:g}<br>εy = %{y:.4f} пм<br>ηy = %{customdata[0]:.3f} мм<br>"
                                         "|f1001| = %{customdata[1]:.2e}<extra></extra>"))
    for nm, i in (("rdt", 1), ("eta", 2)):
        if nm in _methods(d):
            v = float(np.median([r[nm]["ey"] for r in rows])) * 1e12
            f.add_trace(go.Scatter(x=[pts[0][0], pts[-1][0]], y=[v, v], mode="lines", name=f"{nm} (без веса)",
                                   line=dict(color=PAL[i], dash="dot", width=1.5), hoverinfo="skip"))
    f.update_layout(title=f"Вес вертикальной дисперсии w в rdt+eta{label}: медиана εy после коррекции", xaxis_type="log",
                    yaxis_type="log", xaxis_title="w, м^(−1/2) (наблюдаемая w·ηy/√βy)", yaxis_title="εy, пм", **HOV,
                    margin=dict(l=60, r=20, t=50, b=50))
    return [(f, 380)]


def figs_measurement():
    """Пол εy от ошибок измерения: медиана после rdt+eta@30 по набору ручек; опорная — идеальное измерение."""
    rows = []
    f = go.Figure()
    m = "rdt+eta@30"
    for ki, (pref, ideal_tag, knob_name) in enumerate(KNOB_SETS):
        xs, ys = [], []
        for tag, nm in [(None, "идеальное измерение")] + MEAS_ORDER:
            d = load(f"ensemble_{ideal_tag}") if tag is None else load(f"ensemble_{pref}{tag}")
            if d is None:
                continue
            ok = [r for r in _ok(d["rows"]) if int(r["seed"]) < 10]
            if not ok or m not in ok[0]:
                continue
            ey0 = float(np.median([r["base"]["ey"] for r in ok]))
            ey = float(np.median([r[m]["ey"] for r in ok]))
            et = float(np.median([r[m]["etay_rms"] for r in ok]))
            rows.append((knob_name, nm, str(len(ok)), g(ey0 * 1e12, "{:.4f}"), g(ey * 1e12, "{:.4f}"),
                         g(ey0 / ey, "×{:.0f}"), g(et * 1e3, "{:.3f}"),
                         g(float(np.median([r[m]["f1001_rms"] for r in ok])), "{:.2e}")))
            xs.append(nm); ys.append(ey * 1e12)
        if xs:
            f.add_trace(go.Scatter(x=xs, y=ys, mode="markers", name=knob_name, marker=dict(size=11, color=PAL[ki]),
                                   hovertemplate="%{x}<br>εy = %{y:.4f} пм<extra>" + knob_name + "</extra>"))
    if not rows:
        return []
    f.update_layout(title="Пол εy после rdt+eta@30 (допуски × 0,5, машины 0–9): ошибки измерения × набор скью-ручек",
                    yaxis_type="log", yaxis_title="εy, пм (медиана)", **HOV, margin=dict(l=60, r=20, t=50, b=120))
    return [(f, 440), table("Ошибки измерения: медианы по машинам 0–9",
                            ["скью-ручки", "измерение", "машин", "εy до, пм", "εy после, пм", "до / после",
                             "СКО ηy, мм", "СКО |f1001|"], rows, [1.6, 2.4, 0.5, 0.8, 0.8, 0.7, 0.7, 0.8])]


def figs_example(d):
    rows = _ok(d["rows"])
    if not rows or "arrays" not in rows[0]["base"]:
        return []
    r = rows[0]
    s = d.get("s_mon")
    m = next((k for k in _methods(d) if k.startswith("rdt+eta")), _methods(d)[0])
    out = []
    for key, nm, scale, unit in (("f1001_abs", "|f1001|", 1.0, ""), ("f1010_abs", "|f1010|", 1.0, ""),
                                 ("etay", "ηy", 1e3, ", мм"), ("betaIy", "βIy (вертикальная β моды I)", 1.0, ", м")):
        f = go.Figure()
        for i, (lab, src) in enumerate((("до коррекции", r["base"]), (f"после {m}", r[m]))):
            y = np.asarray(src["arrays"][key]) * scale
            f.add_trace(go.Scatter(x=s, y=y, mode="markers", name=lab, marker=dict(size=4, color=PAL[i]),
                                   hovertemplate="s = %{x:.2f} м<br>" + nm + " = %{y:.5g}<extra>" + lab + "</extra>"))
        f.update_layout(title=f"Машина {r['seed']}: {nm} в BPM", xaxis_title="s, м", yaxis_title=nm + unit, **HOV,
                        margin=dict(l=60, r=20, t=50, b=50))
        out.append((f, 330))
    return out


def main(argv=None):
    sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser(description="HTML-отчёт coupling_correct.py")
    ap.add_argument("--out", default=os.path.join(HTML, "coupling_sila26.html"))
    a = ap.parse_args(argv)
    figs = []
    v = load("validate")
    if v:
        figs += figs_validate(v)
    d = load("ensemble_f0.5_methods")
    if d:
        figs += figs_ensemble(d, "Допуски × 0,5 (5 мкм, 50 мкрад, поле 0,025–0,05 %), 120 скью-ручек у корректоров")
        figs += figs_weight(d, " (ручки у корректоров)")
    d = load("ensemble_f0.5_quad")
    if d:
        figs += figs_ensemble(d, "Допуски × 0,5, скью-ручки на всех 322 квадруполях")
        figs += figs_weight(d, " (ручки на квадруполях)")
    d = load("ensemble_f1.0")
    if d:
        figs += figs_ensemble(d, "Полные допуски (10 мкм, 100 мкрад), орбита с гомотопией")
    figs += figs_measurement()
    d = load("ensemble_example")
    if d:
        d["s_mon"] = d.get("s_mon") or None
        figs += figs_example(d)
    if not figs:
        raise SystemExit(f"нет итогов в {OUT} — запустите coupling_correct.py")
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    html = ta._assemble(26, "связь", "SynchrotronSim — RDT, связанная оптика и коррекция связи, решётка 26",
                        "инструмент 6: собственные RDT, Рипкен/Эдвардс–Тенг, коррекция связи и ηy", figs)
    with open(a.out, "w", encoding="utf-8") as f:
        f.write(html)
    print(f"→ {a.out}")


if __name__ == "__main__":
    main()
