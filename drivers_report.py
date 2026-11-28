# -*- coding: utf-8 -*-
"""HTML-отчёт прогона драйвера (drivers.py): постановка, ход и итог — фронт Парето MOGA, индексы Соболя,
элементарные эффекты Морриса, ход байесовской оптимизации, качество суррогата; везде значения под курсором.

    py -3.14 drivers_report.py --tag moga26            # → workspace/results/html/drivers_moga26.html
    py -3.14 drivers_report.py --tag moga26,sobol26     # несколько прогонов — одна страница
"""
import argparse
import json
import os
import sys

import numpy as np
import plotly.graph_objects as go

import traj_analyzer as ta
from synchrotronsim.drivers import VOCS, read_journal

OUT = os.path.join("workspace", "results", "drivers")
HTML = os.path.join("workspace", "results", "html")
PAL = ["#2a6fdb", "#e0612c", "#2e9e5b", "#b04fc4", "#c9a227", "#5a6a7a", "#d43d6b", "#1f9aa5"]

UNITS = {"da_xp": "мм", "da_xm": "мм", "da_yp": "мм", "da_ym": "мм", "da_area": "мм²", "ma": "%", "ma_p": "%",
         "ma_m": "%", "life_h": "ч", "xi_err": "", "nux": "", "nuy": "", "stable": ""}
NAMES = {"da_xp": "ДА +x", "da_xm": "ДА −x", "da_yp": "ДА +y", "da_ym": "ДА −y", "da_area": "площадь ДА",
         "ma": "аксептанс min(δ±)", "ma_p": "аксептанс δ+", "ma_m": "аксептанс δ−", "life_h": "время жизни Тушека",
         "xi_err": "невязка ξ1", "stable": "устойчива"}


def lab(k):
    u = UNITS.get(k, "")
    return f"{NAMES.get(k, k)}{', ' + u if u else ''}"


def load(tag):
    with open(os.path.join(OUT, f"{tag}_meta.json"), encoding="utf-8") as fh:
        meta = json.load(fh)
    jp = os.path.join(OUT, f"{tag}.jsonl")
    recs = read_journal(jp) if os.path.exists(jp) else []
    return meta, recs, VOCS.from_dict(meta["vocs"])


def hover(r, vocs, extra=()):
    keys = vocs.names + vocs.objective_names + [c for c in vocs.constraint_names if c not in vocs.objective_names]
    keys += [k for k in extra if k not in keys]
    parts = []
    for k in keys:
        v = r.get(k)
        parts.append(f"{k} = {v:.4g}" if isinstance(v, (int, float)) and not isinstance(v, bool) else f"{k} = {v}")
    if r.get("_error"):
        parts.append("ошибка: " + str(r.get("_error_str")))
    return "<br>".join(parts)


def fig_setup(meta, vocs, recs):
    sp = meta["spec"]
    rows = [("драйвер", meta["driver"]), ("решётка", sp["lattice"]),
            ("ручки (Δk/k₀)", "; ".join(f"{k}: {'+'.join(v)} [{vocs.variables[k][0]:g}…{vocs.variables[k][1]:g}]"
                                        for k, v in sp["knobs"].items() if k in vocs.variables)),
            ("замки ξ1", "; ".join("+".join(g) for g in sp["lock"]) or "нет"),
            ("метрики", ", ".join(sp["metrics"]) + f"; оборотов {sp['turns']}; срезы nsl {sp['nsl']} + {sp['slices']}"),
            ("цели", ", ".join(f"{k} → {'max' if v == 'MAXIMIZE' else 'min'}" for k, v in vocs.objectives.items())),
            ("ограничения", ", ".join(f"{k} {'<' if c[0] == 'LESS_THAN' else '>'} {c[1]:g}"
                                      for k, c in vocs.constraints.items()) or "нет"),
            ("оценок", f"{len(recs)} (ошибок {sum(bool(r.get('_error')) for r in recs)}), "
                       f"{meta.get('minutes', float('nan')):.1f} мин; {meta.get('started', '')} – {meta.get('finished', '')}")]
    if meta["spec"].get("ws"):
        rows.append(("машина", meta["spec"]["ws"]))
    f = go.Figure(go.Table(columnwidth=[1, 5], header=dict(values=["Постановка", ""], align="left"),
                           cells=dict(values=[[r[0] for r in rows], [str(r[1]) for r in rows]], align="left",
                                      height=26)))
    f.update_layout(title=f"Прогон {meta['tag']}", margin=dict(l=10, r=10, t=40, b=10))
    return f, 120 + 28 * len(rows)


def _real(v, k, F):
    return -F if v.objectives[k] == "MAXIMIZE" else F


def figs_nsga2(meta, recs, vocs):
    out = []
    pop = int(meta["args"]["pop"]) + int(meta["args"]["pop"]) % 2
    o = vocs.objective_names
    if len(o) >= 2:
        k1, k2 = o[0], o[1]
        feas = vocs.feasible(recs)
        f = go.Figure()
        ids = np.array([r["_id"] for r in recs])
        fg = {int(k): int(g) for k, g in (meta.get("first_gen") or {}).items()}
        gen = np.array([fg.get(int(i), int(i) // pop) for i in ids])
        x = np.array([float(r.get(k1, np.nan)) for r in recs])
        y = np.array([float(r.get(k2, np.nan)) for r in recs])
        txt = [hover(r, vocs, ("xi_x", "xi_y")) + f"<br>поколение {g}" for r, g in zip(recs, gen)]
        f.add_trace(go.Scatter(x=x[~feas], y=y[~feas], mode="markers", name="недопустимые",
                               marker=dict(symbol="x", size=7, color="#9aa4ae"), text=np.array(txt)[~feas],
                               hovertemplate="%{text}<extra>недопустимая</extra>"))
        f.add_trace(go.Scatter(x=x[feas], y=y[feas], mode="markers", name="допустимые (цвет — поколение)",
                               marker=dict(size=8, color=gen[feas], colorscale="Viridis", showscale=True,
                                           colorbar=dict(title="поколение"), line=dict(width=0.5, color="white")),
                               text=np.array(txt)[feas], hovertemplate="%{text}<extra></extra>"))
        fr = meta.get("front") or []
        if fr:
            fx = [r.get(k1) for r in fr]
            fy = [r.get(k2) for r in fr]
            f.add_trace(go.Scatter(x=fx, y=fy, mode="lines+markers", name=f"фронт Парето (точек: {len(fr)})",
                                   line=dict(color=PAL[1], width=2), marker=dict(size=10, color=PAL[1]),
                                   text=[hover(r, vocs, ("xi_x", "xi_y")) for r in fr],
                                   hovertemplate="%{text}<extra>фронт</extra>"))
        d = meta.get("design")
        if d:
            f.add_trace(go.Scatter(x=[d.get(k1)], y=[d.get(k2)], mode="markers", name="проект",
                                   marker=dict(symbol="star", size=18, color="#d4a017", line=dict(width=1, color="black")),
                                   text=[hover(d, vocs)], hovertemplate="%{text}<extra>проект</extra>"))
        ver = (meta.get("verify") or {}).get("rows") if isinstance(meta.get("verify"), dict) else None
        if ver:
            f.add_trace(go.Scatter(x=[r.get(k1) for r in ver], y=[r.get(k2) for r in ver], mode="markers",
                                   name=f"проверка {meta['verify']['turns']} оборотов",
                                   marker=dict(symbol="diamond-open", size=13, color=PAL[3], line=dict(width=2)),
                                   text=[hover(r, vocs) for r in ver], hovertemplate="%{text}<extra>проверка</extra>"))
        f.update_layout(title=f"MOGA: все оценки и фронт Парето (оценок: {len(recs)}, поколений: "
                              f"{len(meta.get('generations', [])) - 1})", xaxis_title=lab(k1), yaxis_title=lab(k2),
                        hovermode="closest", legend=dict(orientation="h", y=-0.15))
        out.append((f, 620))
    gens = meta.get("generations") or []
    if gens:
        f = go.Figure()
        g = [r["gen"] for r in gens]
        if any("hv" in r for r in gens):
            f.add_trace(go.Scatter(x=g, y=[r.get("hv") for r in gens], mode="lines+markers", name="гиперобъём архива",
                                   line=dict(color=PAL[0], width=2), marker=dict(size=7)))
        for j, k in enumerate(o):
            f.add_trace(go.Scatter(x=g, y=[r.get("best_" + k) for r in gens], mode="lines+markers",
                                   name=f"лучшее {lab(k)}", yaxis="y2", line=dict(color=PAL[(j + 1) % 8], width=2,
                                                                                    dash="dot"), marker=dict(size=7)))
        f.update_layout(title="Ход MOGA по поколениям", xaxis_title="поколение", yaxis_title="гиперобъём",
                        yaxis2=dict(title="лучшее значение цели в поколении", overlaying="y", side="right"),
                        hovermode="x unified", legend=dict(orientation="h", y=-0.2))
        out.append((f, 420))
    fr = meta.get("front") or []
    if fr:
        f = go.Figure()
        for j, n in enumerate(vocs.names):
            f.add_trace(go.Scatter(x=list(range(1, len(fr) + 1)), y=[r.get(n) for r in fr], mode="lines+markers",
                                   name=n, line=dict(color=PAL[j % 8], width=2), marker=dict(size=7)))
        lk = [k for k in fr[0] if k.startswith("lock_")]
        for j, n in enumerate(lk):
            f.add_trace(go.Scatter(x=list(range(1, len(fr) + 1)), y=[r.get(n) for r in fr], mode="lines+markers",
                                   name=n.replace("lock_", "замок "), line=dict(color=PAL[(j + 5) % 8], width=1.5,
                                                                                 dash="dash"), marker=dict(size=6)))
        f.update_layout(title=f"Настройки точек фронта (по возрастанию {lab(o[0])})",
                        xaxis_title="точка фронта", yaxis_title="Δk/k₀", hovermode="x unified",
                        legend=dict(orientation="h", y=-0.2))
        out.append((f, 420))
    return out


def fig_table(title, header, cols):
    n = len(cols[0]) if cols else 0
    f = go.Figure(go.Table(header=dict(values=header, align="left"),
                           cells=dict(values=cols, align="left", height=24)))
    f.update_layout(title=title, margin=dict(l=10, r=10, t=40, b=10))
    return f, 130 + 26 * (n + 1)


def fmt(v, d=3):
    return f"{v:.{d}f}" if isinstance(v, (int, float)) and not isinstance(v, bool) and np.isfinite(v) else str(v)


def front_table(meta, vocs, rows, title):
    keys = vocs.names + vocs.objective_names + [c for c in vocs.constraint_names if c not in vocs.objective_names]
    keys += [k for k in ("life_h", "lma_p_med", "lma_n_med", "da_xp", "da_yp")
             if k not in keys and any(k in r for r in rows)]
    keys += [k for k in rows[0] if k.startswith("lock_")]
    return fig_table(title, keys, [[fmt(r.get(k)) for r in rows] for k in keys])


def figs_sobol(meta, vocs):
    out = []
    for o, s in (meta.get("sobol") or {}).items():
        f = go.Figure()
        f.add_trace(go.Bar(x=s["names"], y=s["S1"], name="S1 (главный эффект)", marker_color=PAL[0],
                           error_y=dict(type="data", array=s["S1_conf"], visible=True),
                           hovertemplate="%{x}: S1 = %{y:.3f} ± %{error_y.array:.3f}<extra></extra>"))
        f.add_trace(go.Bar(x=s["names"], y=s["ST"], name="ST (полный, с взаимодействиями)", marker_color=PAL[1],
                           error_y=dict(type="data", array=s["ST_conf"], visible=True),
                           hovertemplate="%{x}: ST = %{y:.3f} ± %{error_y.array:.3f}<extra></extra>"))
        f.update_layout(barmode="group", title=f"Индексы Соболя: {lab(o)} (среднее {s['mean']:.3g}, "
                                               f"σ {np.sqrt(s['var']):.3g}; строк {s['n_used']}/{s['n']})",
                        yaxis_title="доля дисперсии", legend=dict(orientation="h", y=-0.2))
        out.append((f, 400))
    return out


def figs_morris(meta, vocs):
    out = []
    for o, m in (meta.get("morris") or {}).items():
        f = go.Figure(go.Scatter(x=m["mu_star"], y=m["sigma"], mode="markers+text", text=vocs.names,
                                 textposition="top center", marker=dict(size=12, color=PAL[0]),
                                 hovertemplate="%{text}: μ* = %{x:.3g}, σ = %{y:.3g}<extra></extra>"))
        f.update_layout(title=f"Моррис: {lab(o)} — важность μ* и нелинейность/взаимодействия σ",
                        xaxis_title="μ* (на ширину диапазона)", yaxis_title="σ")
        out.append((f, 420))
    return out


def figs_bo(meta, recs, vocs):
    k = vocs.objective_names[0]
    F = vocs.objective_matrix(recs)[:, 0]
    feas = vocs.feasible(recs)
    best, cur = [], np.inf
    for fi, ok in zip(F, feas):
        if ok and fi < cur:
            cur = fi
        best.append(_real(vocs, k, cur) if np.isfinite(cur) else None)
    y = [r.get(k) for r in recs]
    f = go.Figure()
    f.add_trace(go.Scatter(x=list(range(len(recs))), y=y, mode="markers", name="оценки",
                           marker=dict(size=9, color=["#2e9e5b" if ok else "#d43d6b" for ok in feas],
                                       symbol=["circle" if ok else "x" for ok in feas]),
                           text=[hover(r, vocs) for r in recs], hovertemplate="%{text}<extra></extra>"))
    f.add_trace(go.Scatter(x=list(range(len(recs))), y=best, mode="lines", name="лучшее допустимое",
                           line=dict(color=PAL[0], width=2, shape="hv")))
    title = ("Безопасная BO" if meta.get("safe") else "BO") + f": {lab(k)}; нарушений ограничений " \
        f"{meta.get('n_unsafe', '—')} (зелёные — допустимые, красные ✕ — нарушили)"
    f.update_layout(title=title, xaxis_title="номер оценки", yaxis_title=lab(k), hovermode="closest",
                    legend=dict(orientation="h", y=-0.2))
    out = [(f, 440)]
    f = go.Figure()
    for j, n in enumerate(vocs.names):
        f.add_trace(go.Scatter(x=list(range(len(recs))), y=[r.get(n) for r in recs], mode="lines+markers", name=n,
                               line=dict(color=PAL[j % 8], width=1.5), marker=dict(size=6)))
    f.update_layout(title="Путь настроек", xaxis_title="номер оценки", yaxis_title="Δk/k₀", hovermode="x unified",
                    legend=dict(orientation="h", y=-0.2))
    out.append((f, 380))
    return out


def figs_pce(meta, vocs):
    out = []
    for o, s in (meta.get("pce") or {}).items():
        f = go.Figure()
        a, p = np.array(s["actual"], float), np.array(s["pred"], float)
        lo, hi = np.nanmin(np.r_[a, p]), np.nanmax(np.r_[a, p])
        f.add_trace(go.Scatter(x=a, y=p, mode="markers", name="точки плана", marker=dict(size=8, color=PAL[0]),
                               hovertemplate="трекинг %{x:.4g} → суррогат %{y:.4g}<extra></extra>"))
        f.add_trace(go.Scatter(x=[lo, hi], y=[lo, hi], mode="lines", name="y = x", line=dict(color="#888", dash="dash")))
        f.update_layout(title=f"PCE {lab(o)}: степень {s['degree']}, членов {s['n_terms']}, точек {s['n_fit']}, "
                              f"ε_LOO {s['loo']:.3f}", xaxis_title="трекинг", yaxis_title="суррогат",
                        legend=dict(orientation="h", y=-0.2))
        out.append((f, 420))
        f = go.Figure()
        f.add_trace(go.Bar(x=vocs.names, y=s["S1"], name="S1", marker_color=PAL[0],
                           hovertemplate="%{x}: S1 = %{y:.3f}<extra></extra>"))
        f.add_trace(go.Bar(x=vocs.names, y=s["ST"], name="ST", marker_color=PAL[1],
                           hovertemplate="%{x}: ST = %{y:.3f}<extra></extra>"))
        f.update_layout(barmode="group", title=f"Индексы Соболя из коэффициентов PCE: {lab(o)}",
                        yaxis_title="доля дисперсии", legend=dict(orientation="h", y=-0.2))
        out.append((f, 360))
    ver = meta.get("verify")
    if isinstance(ver, list) and ver:
        keys = vocs.names
        cols = [[fmt(v["x"][k]) for v in ver] for k in keys]
        hdr = list(keys)
        for o in vocs.objective_names:
            hdr += [f"{o} суррогат", f"{o} трекинг"]
            cols += [[fmt(v["surrogate"].get(o)) for v in ver], [fmt(v["real"].get(o)) for v in ver]]
        out.append(fig_table("Фронт суррогата, проверенный трекингом", hdr, cols))
    return out


def figs_surrogate(meta, recs, vocs):
    """MOGA на суррогате с дозаправкой: точки плана, проверенные по раундам, фронты до и после; таблица раундов."""
    out = []
    o = vocs.objective_names
    rounds = meta.get("rounds") or []
    if len(o) >= 2:
        k1, k2 = o[0], o[1]
        src = os.path.join(OUT, f"{meta.get('from')}.jsonl")
        base = [r for r in read_journal(src) if not r.get("_error")] if os.path.exists(src) else []
        f = go.Figure()
        f.add_trace(go.Scatter(x=[r.get(k1) for r in base], y=[r.get(k2) for r in base], mode="markers",
                               name=f"план {meta.get('from')} ({len(base)})", marker=dict(size=6, color="#9aa4ae"),
                               text=[hover(r, vocs) for r in base], hovertemplate="%{text}<extra>план</extra>"))
        rv = meta.get("verify") or []
        for k in sorted({v.get("round", 1) for v in rv}):
            vv = [v for v in rv if v.get("round", 1) == k]
            f.add_trace(go.Scatter(x=[v["real"].get(k1) for v in vv], y=[v["real"].get(k2) for v in vv],
                                   mode="markers", name=f"раунд {k}: трекинг",
                                   marker=dict(size=10, color=PAL[(k - 1) % 8], line=dict(width=1, color="white")),
                                   text=["<br>".join([f"{q} = {x:.4g}" for q, x in v["x"].items()]
                                                     + [f"{q}: суррогат {v['surrogate'].get(q, float('nan')):.4g}, "
                                                        f"трекинг {v['real'].get(q, float('nan')):.4g}" for q in o])
                                         for v in vv], hovertemplate="%{text}<extra></extra>"))
        for key, name, col, dash in (("base_front", "фронт плана", "#5a6a7a", "dot"),
                                     ("front", "фронт после раундов", PAL[1], "solid")):
            fr = meta.get(key) or []
            if fr:
                f.add_trace(go.Scatter(x=[r.get(k1) for r in fr], y=[r.get(k2) for r in fr], mode="lines+markers",
                                       name=f"{name} (точек: {len(fr)})", line=dict(color=col, width=2, dash=dash),
                                       marker=dict(size=7, color=col), text=[hover(r, vocs) for r in fr],
                                       hovertemplate="%{text}<extra>" + name + "</extra>"))
        d0 = [r for r in base if all(r.get(n) == 0.0 for n in vocs.names)]
        if d0:
            f.add_trace(go.Scatter(x=[d0[0].get(k1)], y=[d0[0].get(k2)], mode="markers", name="проект",
                                   marker=dict(symbol="star", size=18, color="#d4a017", line=dict(width=1, color="black")),
                                   text=[hover(d0[0], vocs)], hovertemplate="%{text}<extra>проект</extra>"))
        f.update_layout(title=f"MOGA на суррогате ({meta.get('model', 'pce')}) с дозаправкой: раундов {len(rounds)}",
                        xaxis_title=lab(k1), yaxis_title=lab(k2), hovermode="closest",
                        legend=dict(orientation="h", y=-0.15))
        out.append((f, 600))
    if rounds:
        hdr = ["раунд", "точек для модели", "фронт суррогата"] + [f"ошибка {q}" for q in o]
        cols = [[r["round"] for r in rounds], [r["n_data"] for r in rounds], [r["surrogate_front"] for r in rounds]]
        cols += [[fmt(r["mae"].get(q)) for r in rounds] for q in o]
        out.append(fig_table("Раунды: средняя |суррогат − трекинг| на проверенных точках", hdr, cols))
    return out


def build(tags):
    figs, subs = [], []
    for tag in tags:
        meta, recs, vocs = load(tag)
        figs.append(fig_setup(meta, vocs, recs))
        d = meta["driver"]
        if d == "nsga2":
            figs += figs_nsga2(meta, recs, vocs)
            fr = meta.get("front") or []
            if fr:
                figs.append(front_table(meta, vocs, fr, f"Фронт Парето (точек: {len(fr)}; оборотов: {meta['spec']['turns']})"))
            ver = meta.get("verify")
            if isinstance(ver, dict) and ver.get("rows"):
                figs.append(front_table(meta, vocs, ver["rows"], f"Проверка: проект и точки фронта, "
                                                                 f"{ver['turns']} оборотов"))
        elif d == "sobol":
            figs += figs_sobol(meta, vocs)
        elif d == "morris":
            figs += figs_morris(meta, vocs)
        elif d == "bo":
            figs += figs_bo(meta, recs, vocs)
            b = meta.get("best")
            if b:
                d0 = [r for r in recs if not r.get("_error") and all(r.get(n) == 0.0 for n in vocs.names)]
                rows = d0[:1] + [b]
                figs.append(front_table(meta, vocs, rows, "Старт (проект) и лучшая найденная настройка"))
        elif d == "pce":
            figs += figs_pce(meta, vocs)
        elif d == "surrogate-moga":
            if meta.get("rounds"):
                figs += figs_surrogate(meta, recs, vocs)
            else:                                                # прогон без раундов (до 2026-11-28)
                figs += figs_pce(meta, vocs)
        subs.append(f"{tag}: {d}, оценок: {len(recs)}")
    title = "SynchrotronSim — драйверы опытов: " + ", ".join(tags)
    html = ta._assemble(0, "drivers", title, " · ".join(subs), figs)
    return html.replace("Анализ траектории 0·drivers", "Драйверы: " + ", ".join(tags))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tag", required=True, help="тег(и) прогона через запятую")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    sys.stdout.reconfigure(encoding="utf-8")
    tags = [t.strip() for t in a.tag.split(",") if t.strip()]
    out = a.out or os.path.join(HTML, f"drivers_{'_'.join(tags)}.html")
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out, "w", encoding="utf-8") as fh:
        fh.write(build(tags))
    print(out)


if __name__ == "__main__":
    main()
