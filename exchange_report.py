# -*- coding: utf-8 -*-
"""HTML-отчёт инструмента 9: третий эталон (pyAT, MAD-X) и обмен (exchange_check.py). Значения под курсором.

    py -3.14 exchange_report.py      # → workspace/results/html/exchange.html
"""
import json
import math
import os
import sys

import numpy as np
import plotly.graph_objects as go

import traj_analyzer as ta

OUT = os.path.join("workspace", "results", "exchange")
HTML = os.path.join("workspace", "results", "html")
PAL = ["#2a6fdb", "#e0612c", "#2e9e5b", "#b04fc4", "#c9a227", "#5a6a7a"]
HOV = dict(hovermode="closest")
NAME = {"sib": "Сибирь-2", "26": "СИЛА-26"}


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


def figs(mach, d):
    out = []
    o = d.get("optics")
    if o:
        rows = []
        for key, lab in (("ss", "SynchrotronSim"), ("ss_e2", "SynchrotronSim, грань 2-го порядка"),
                         ("pyat", "pyAT обычный (разложенный H)"),
                         ("pyat_exact", "pyAT точный (Exact*Pass)")):
            for nsl in ("8", "40"):
                v = (o.get(key) or {}).get(nsl) or (o.get(key) or {}).get(int(nsl))
                if v:
                    rows.append((lab, nsl, g(v["nu"][0], "{:.6f}"), g(v["nu"][1], "{:.6f}"), g(v["xi"][0], "{:+.4f}"),
                                 g(v["xi"][1], "{:+.4f}")))
        v = o["madx"]
        rows.append(("MAD-X (точные матрицы, twiss chrom)", "—", g(v["nu"][0], "{:.6f}"), g(v["nu"][1], "{:.6f}"),
                     g(v["xi"][0], "{:+.4f}"), g(v["xi"][1], "{:+.4f}")))
        out.append(table(f"{NAME[mach]}: частоты и хроматичность", ["код", "срезов/шагов", "νx", "νy", "ξx", "ξy"], rows,
                         [2.2, 0.8, 1, 1, 0.8, 0.8]))
        b = o.get("beta_vs_madx")
        if b:
            f = go.Figure()
            for i, (k, lab) in enumerate((("dbx", "βx"), ("dby", "βy"))):
                f.add_trace(go.Scatter(x=b["s"], y=b[k], mode="markers", name=lab, marker=dict(size=3, color=PAL[i]),
                                       hovertemplate="s = %{x:.2f} м<br>Δβ/β = %{y:.2e}<extra>" + lab + "</extra>"))
            f.update_layout(title=f"{NAME[mach]}: β SynchrotronSim (40 срезов) / MAD-X − 1 по элементам",
                            xaxis_title="s, м", yaxis_title="Δβ/β", **HOV, margin=dict(l=70, r=20, t=50, b=50))
            out.append((f, 340))
        bm = o.get("bend_matrix")
        if bm:
            rows = [(g(rw["delta"], "{:+.0e}"), g(rw["xp_entry"], "{:+.3e}"), g(rw["ss_R43"], "{:+.3e}"),
                     g(rw["pyAT обычный"], "{:+.3e}"), g(rw["pyAT точный"], "{:+.3e}")) for rw in bm["rows"]]
            out.append(table(f"{NAME[mach]}: изгиб {bm['dev']} (L {bm['L']:.3f} м) вне импульса — R43 (вертикальная "
                             "фокусировка): член края второго порядка", ["δ", "x′ на входе", "R43 ядро",
                                                                          "R43 pyAT обычный", "R43 pyAT точный"],
                             rows, [0.6, 1, 1, 1, 1]))
    rd = d.get("radiation")
    if rd:
        rows = []
        for k, lab, sc, fmt in (("U0_mev", "U0, МэВ", 1, "{:.6f}"), ("Jx", "Jx", 1, "{:.6f}"),
                                ("ex0", "εx0, пм", 1e12, "{:.5f}"), ("sp0", "σδ0, 10⁻³", 1e3, "{:.6f}"),
                                ("taux", "τx, мс", 1e3, "{:.5f}"), ("alphac", "αc", 1, "{:.6e}"),
                                ("I2", "I2", 1, "{:.6g}"), ("I4", "I4", 1, "{:.6g}"), ("I5", "I5", 1, "{:.6g}")):
            a, b = rd["ss"][k], rd["pyat"][k]
            rows.append((lab, g(a * sc, fmt), g(b * sc, fmt), g((a / b - 1) * 100, "{:+.4f} %")))
        out.append(table(f"{NAME[mach]}: радиационные параметры (40 срезов)", ["величина", "SynchrotronSim", "pyAT", "откл."],
                         rows, [1, 1, 1, 0.8]))
    tr = d.get("tracking")
    if tr:
        rows = [("точный" if r_["exact"] else "обычный", str(r_["turns"]), *[g(v, "{:.2e}") for v in r_["dmax"]])
                for r_ in tr["rows"]]
        out.append(table(f"{NAME[mach]}: трекинг против pyAT при 8 шагах — max|Δ| (две частицы, одна вне импульса)",
                         ["pyAT", "оборотов", "x, м", "px", "y, м", "py"], rows, [1, 0.8, 1, 1, 1, 1]))
    ad = d.get("adts")
    if ad:
        rows = [(k, g(ad["nf"][k], "{:+.4g}"), g(ad["pyat"][k], "{:+.4g}"), g((ad["pyat"][k] / ad["nf"][k] - 1) * 100, "{:+.2f} %"))
                for k in ("dnux/dJx", "dnuy/dJx", "dnux/dJy", "dnuy/dJy")]
        out.append(table(f"{NAME[mach]}: ADTS — нормальная форма ядра (точные тела) против трекинга pyAT (40 шагов)",
                         ["коэффициент, 1/м", "SynchrotronSim НФ", "pyAT detuning", "откл."], rows, [1, 1, 1, 0.8]))
    op = d.get("openpmd")
    if op:
        out.append(table("openPMD (HDF5): запись и чтение пучка", ["частиц", "заряд, Кл", "max|Δ| после круга"],
                         [(str(op["n"]), g(op["total_charge"], "{:.3e}"), g(op["roundtrip_max"], "{:.1e}"))], [1, 1, 1]))
    return out


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    fs = []
    for mach in ("sib", "26"):
        d = load(f"check_{mach}")
        if d:
            fs += figs(mach, d)
    if not fs:
        raise SystemExit("нет итогов — запустите exchange_check.py")
    os.makedirs(HTML, exist_ok=True)
    p = os.path.join(HTML, "exchange.html")
    html = ta._assemble(26, "обмен", "SynchrotronSim — третий эталон: pyAT и MAD-X",
                        "инструмент 9: та же решётка, переданная через synchrotronsim.exchange", fs)
    with open(p, "w", encoding="utf-8") as f:
        f.write(html)
    print(f"→ {p}")


if __name__ == "__main__":
    main()
