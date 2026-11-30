# -*- coding: utf-8 -*-
"""HTML-отчёт инструмента 14: подъём энергии и несколько машин в одном опыте (ramp_check.py). Значения под курсором.

    py -3.14 ramp_report.py      # → workspace/results/html/ramp.html
"""
import json
import math
import os
import sys

import numpy as np
import plotly.graph_objects as go

import traj_analyzer as ta

OUT = os.path.join("workspace", "results", "ramp")
HTML = os.path.join("workspace", "results", "html")
PAL = ["#2a6fdb", "#e0612c", "#2e9e5b", "#b04fc4", "#c9a227", "#5a6a7a"]
LAY = dict(margin=dict(l=70, r=20, t=60, b=50))


def load(name):
    p = os.path.join(OUT, f"{name}.json")
    if not os.path.exists(p):
        return None
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def wrap(text, width=95):
    """Перенос длинного заголовка по пробелам (<br>): plotly сам заголовки не переносит."""
    out, line = [], ""
    for w in str(text).split(" "):
        if line and len(line) + 1 + len(w) > width:
            out.append(line); line = w
        else:
            line = f"{line} {w}" if line else w
    out.append(line)
    return "<br>".join(out)


def table(title, head, rows, widths=None, chars=None):
    """Таблица; высота строки — по самой длинной ячейке (chars — символов в строке первого столбца)."""
    cols = [list(c) for c in zip(*rows)] if rows else [[] for _ in head]
    t = wrap(title)
    f = go.Figure(go.Table(columnwidth=widths or [1] * len(head), header=dict(values=head, align="left"),
                           cells=dict(values=cols, align="left", height=24)))
    f.update_layout(title=t, margin=dict(l=10, r=10, t=40 + 18 * t.count("<br>"), b=10))
    lines = [max(1, math.ceil(len(str(r[0])) / chars)) if chars else 1 for r in rows]
    return f, 110 + 18 * t.count("<br>") + sum(8 + 18 * k for k in lines) + 16


def arr(x):
    return np.array([np.nan if v is None else v for v in x], float) if not isinstance(x[0], list) else \
        np.array([[np.nan if v is None else v for v in r] for r in x], float)


def fig_validate(v):
    rows = []
    en = v["energy"]
    rows.append(("энергия на ходу (450 → 2500 МэВ) ≡ кольцу, собранному на 2500 МэВ: квантовое СИ, ВЧ, после RESET",
                 f"ext {en['ext']['track']:.0e} / {en['ext']['after_reset']:.0e}, "
                 f"pipe {en['pipe']['track']:.0e} / {en['pipe']['after_reset']:.0e}"))
    for q in v["nu_s"]:
        rows.append((f"ν_s ядра против √(h·η·V/(2πE)) при {q['E']:.0f} МэВ",
                     f"{q['kernel']:.6f} / {q['formula']:.6f} ({q['kernel'] / q['formula'] - 1:+.1e})"))
    a = v["adiabatic"]
    rows.append(("без СИ, подъём 450 → 2500 МэВ за 3000 оборотов: εx·p и εy·p в конце (к началу)",
                 f"{a['epx_p'][-1]:.4f} / {a['epy_p'][-1]:.4f}"))
    if "epz_E" in a:
        rows.append(("без СИ: продольный собственный эмиттанс εz·E в конце (к началу); σδ·σz огибающей / εz трекинга",
                     f"{a['epz_E'][-1]:.4f}; {a['epz_env_end']:.4e} / {a['epz_end']:.4e}"))
    rows.append(("без СИ: σδ и σz в конце — трекинг / продольный инвариант ∮ΔE dt",
                 f"{a['sigd_end'][0]:.3e} / {a['sigd_end'][1]:.3e}; {a['sigz_end'][0] * 1e3:.3f} / "
                 f"{a['sigz_end'][1] * 1e3:.3f} мм"))
    e = v["eddy"]
    rows.append((f"вихревые токи (ṗ/p = {e['pdot_over_p']:g} 1/с, камера-допущение): Δξx, Δξy ядра / интеграл 1-го порядка",
                 f"{e['kernel'][0]:+.4f}, {e['kernel'][1]:+.4f} / {e['formula'][0]:+.4f}, {e['formula'][1]:+.4f}"))
    for u in v["uniform_mistrack"]:
        rows.append((f"все магниты ×(1 {'+' if u['eps'] > 0 else '−'} {abs(u['eps']):g}) (изгибы — FSE): δ − δ0, Δνx, Δνy",
                     f"{u['delta']:+.6e}, {u['dnux']:+.1e}, {u['dnuy']:+.1e}"))
    for q in v["quad_mistrack"]:
        rows.append((f"квадруполи ×(1 + {q['eps']:g}): Δνx, Δνy ядра / (1/4π)∫β·Δk1 ds",
                     f"{q['kernel'][0]:+.5f}, {q['kernel'][1]:+.5f} / {q['formula'][0]:+.5f}, {q['formula'][1]:+.5f}"))
    out = [table("Сверки (Сибирь-2)", ["проверка", "итог"], rows, [3, 1.6], chars=80)]
    f = go.Figure()
    tu = arr(a["turn"])
    f.add_trace(go.Scatter(x=tu, y=arr(a["epx_p"]), mode="lines+markers", name="εx·p / (εx·p)₀", marker=dict(size=4),
                           line=dict(width=2, color=PAL[0]), hovertemplate="оборот %{x}<br>%{y:.5f}<extra></extra>"))
    f.add_trace(go.Scatter(x=tu, y=arr(a["epy_p"]), mode="lines+markers", name="εy·p / (εy·p)₀", marker=dict(size=4),
                           line=dict(width=2, color=PAL[1]), hovertemplate="оборот %{x}<br>%{y:.5f}<extra></extra>"))
    f.update_layout(title="Адиабатическое затухание без СИ: нормированный эмиттанс εp постоянен (400 частиц)",
                    xaxis_title="оборот", yaxis_title="εp / (εp)₀", hovermode="x unified", **LAY)
    out.append((f, 340))
    f = go.Figure()
    f.add_trace(go.Scatter(x=tu, y=arr(a["sigd"]), mode="markers", name="σδ трекинг", marker=dict(size=5, color=PAL[2]),
                           hovertemplate="оборот %{x}<br>σδ %{y:.4e}<extra></extra>"))
    f.add_trace(go.Scatter(x=arr(a["env_t"]), y=arr(a["env_sigd"]), mode="lines", name="σδ огибающая (инвариант)",
                           line=dict(width=2, color=PAL[2]), hovertemplate="оборот %{x:.0f}<br>σδ %{y:.4e}<extra></extra>"))
    f.update_layout(title="Без СИ: σδ ∝ (V·cos φs)^¼·E^(−¾) — трекинг ядра и продольный инвариант",
                    xaxis_title="оборот", yaxis_title="σδ", hovermode="closest", **LAY)
    out.append((f, 340))
    return out


def fig_fast(d):
    tr, env = d["track"], d["env"]
    T0 = d["T0"]
    tt = arr(tr["turn"]) * T0 * 1e3
    te = arr(env["t"]) * 1e3
    E = arr(tr["E"])
    eps = arr(tr["eps"]); sig = arr(tr["sigma"])
    out = []
    for title, ytit, series, ylog in (
            ("εx: трекинг цепочкой (квантовое СИ ядра) против огибающей; пунктир — равновесие ε_eq(E)", "εx, м·рад",
             [("трекинг", tt, eps[:, 0], "markers", PAL[0]), ("огибающая", te, arr(env["eps_x"]), "lines", PAL[0]),
              ("равновесие", te, arr(env["eps_x_eq"]), "dash", PAL[5])], False),
            ("εy: адиабатика и затухание (у плоского кольца без ошибок равновесие ≈ 0)", "εy, м·рад",
             [("трекинг", tt, eps[:, 1], "markers", PAL[1]), ("огибающая", te, arr(env["eps_y"]), "lines", PAL[1])], True),
            ("σδ", "σδ", [("трекинг", tt, sig[:, 5], "markers", PAL[2]), ("огибающая", te, arr(env["sigma_delta"]), "lines",
                                                                          PAL[2]),
                          ("равновесие", te, arr(env["sigma_delta_eq"]), "dash", PAL[5])], False),
            ("σz", "σz, мм", [("трекинг", tt, sig[:, 4] * 1e3, "markers", PAL[3]),
                              ("огибающая", te, arr(env["sigma_z"]) * 1e3, "lines", PAL[3])], False)):
        f = go.Figure()
        for name, x, y, mode, col in series:
            if mode == "markers":
                f.add_trace(go.Scatter(x=x, y=y, mode="markers", name=name, marker=dict(size=4, color=col),
                                       customdata=E, hovertemplate="t %{x:.3f} мс (E %{customdata:.1f} МэВ)<br>%{y:.4e}"
                                                                   "<extra>трекинг</extra>"))
            else:
                f.add_trace(go.Scatter(x=x, y=y, mode="lines", name=name,
                                       line=dict(width=2 if mode == "lines" else 1.5, color=col,
                                                 dash="dot" if mode == "dash" else None),
                                       hovertemplate="t %{x:.3f} мс<br>%{y:.4e}<extra>" + name + "</extra>"))
        f.update_layout(title=title, xaxis_title="t, мс (подъём 450 → 2500 МэВ, затем стол)", yaxis_title=ytit,
                        yaxis_type="log" if ylog else "linear", hovermode="closest", **LAY)
        out.append((f, 340))
    rows = []
    for k, nm in (("rel_eps_x", "εx"), ("rel_eps_y", "εy"), ("rel_sigma_delta", "σδ"), ("rel_sigma_z", "σz")):
        rr = arr(d[k])
        rows.append((nm, f"{np.nanmean(np.abs(rr)):.3f}", f"{np.nanmax(np.abs(rr)):.3f}", f"{rr[-1]:+.3f}"))
    st = d["stages"]
    rows2 = [(s["name"], s["kind"], f"{s['n_alive']}", f"{s['efficiency']:.4f}", f"{s['E_mev']:.1f}",
              f"{s['eps'][0]:.3e}", f"{s['eps'][1]:.3e}", f"{s['sigma'][5]:.3e}") for s in st]
    out.insert(0, table(f"Цепочка: {d['n']} частиц, подъём {d['ramp_turns']} оборотов (cos), стол {d['flat_turns']}, "
                        f"ВЧ {d['V']:g} МВ с программой фазы", ["звено", "вид", "живых", "эффективность", "E, МэВ",
                                                                  "εx", "εy", "σδ"], rows2))
    out.insert(1, table("Трекинг / огибающая − 1 по записям (статистика выборки ~√(2/n))",
                        ["величина", "среднее |·|", "макс |·|", "в конце"], rows))
    return out


def fig_siberia(s):
    rows = []
    for q in s["rows"]:
        rows.append((f"{q['duration']:g}", q["rf"], f"{q['eps_end_ramp']:.3e}", f"{q['eps_eq_top']:.3e}",
                     f"{q['sigd_end_ramp']:.3e}", f"{q['max_U']:.3f}", f"{q['max_V']:.3f}", f"{q['min_delta_max']:.3e}",
                     f"{q['pdot_max']:.3g}", f"{q['dxi_eddy'][0]:+.3g} / {q['dxi_eddy'][1]:+.3g}"))
    out = [table(f"Сибирь-2: подъём 450 → 2500 МэВ (cos) из равновесия 450 МэВ; τx = {s['taux_inj']:.3f} с при 450 МэВ, "
                 f"{s['taux_top'] * 1e3:.2f} мс при 2500 МэВ; камера для вихревых токов — допущение "
                 f"(σ {s['eddy']['sigma']:.3g} См/м, d {s['eddy']['d'] * 1e3:g} мм, g {s['eddy']['g'] * 1e3:g} мм)",
                 ["T, с", "ВЧ", "εx в конце подъёма", "ε_eq 2500", "σδ в конце подъёма", "max U, МэВ", "max V, МВ",
                  "min δ_max", "max ṗ/p, 1/с", "Δξx / Δξy вихр."], rows,
                 [0.5, 0.5, 1, 0.9, 1, 0.8, 0.8, 0.8, 0.8, 1.2])]
    f = go.Figure()
    k = 0
    for key, c in s["curves"].items():
        if not key.startswith("const"):
            continue
        E = arr(c["E"])
        f.add_trace(go.Scatter(x=E, y=arr(c["eps_x"]), mode="lines", name=f"T = {key.split('_')[1]} с",
                               line=dict(width=2, color=PAL[k % len(PAL)]),
                               hovertemplate="E %{x:.1f} МэВ<br>εx %{y:.3e}<extra></extra>"))
        k += 1
    c = s["curves"]["const_1"]
    f.add_trace(go.Scatter(x=arr(c["E"]), y=arr(c["eps_x_eq"]), mode="lines", name="равновесие ε_eq(E) ∝ γ²",
                           line=dict(width=1.5, dash="dot", color=PAL[5]),
                           hovertemplate="E %{x:.1f} МэВ<br>ε_eq %{y:.3e}<extra></extra>"))
    f.update_layout(title="εx по энергии во время подъёма разной длительности (огибающая): при T ≳ 0,1 с пучок идёт по "
                          "равновесию, быстрее — отстаёт и догоняет на столе", xaxis_title="E, МэВ",
                    yaxis_title="εx, м·рад", yaxis_type="log", hovermode="closest", **LAY)
    out.append((f, 400))
    return out


def fig_sila(d):
    tw = d["twiss"]
    f = go.Figure()
    for k, (case, name) in enumerate((("chamber22", "камера Ø22 мм по кольцу (допущение БД)"),
                                      ("no_chamber", "без камеры (только динамическая апертура)"))):
        R = d["cases"].get(case)
        if not R:
            continue
        x = np.array([q["offset_mm"] for q in R], float)
        y = np.array([q["efficiency"] for q in R], float)
        A = np.array([q["A_mm_mrad"] for q in R], float)
        f.add_trace(go.Scatter(x=x, y=y, mode="lines+markers", name=name, marker=dict(size=7, color=PAL[k]),
                               line=dict(width=2, color=PAL[k]), customdata=A,
                               hovertemplate="смещение %{x} мм (A = %{customdata:.2f} мм·мрад)<br>эффективность "
                                             "%{y:.4f}<extra></extra>"))
    pp = d["paper"]
    xa = math.sqrt(pp["acceptance"] * tw["betax"]) * 1e3
    f.add_trace(go.Scatter(x=[xa, xa], y=[0, 1], mode="lines", name=f"аксептанс статьи 29 мм·мрад при βx = "
                                                                     f"{tw['betax']:.2f} м: {xa:.1f} мм",
                           line=dict(width=1.5, dash="dash", color=PAL[4]), hoverinfo="skip"))
    amps = pp.get("amplitude", [5e-3, 2.5e-3])
    f.add_trace(go.Scatter(x=[amps[0] * 1e3, amps[1] * 1e3], y=[0.99, 0.99], mode="markers+text",
                           name="статья: амплитуда после бампа (септум 21 / 17 мм), эффективность > 99 %",
                           marker=dict(size=11, symbol="star", color=PAL[3]), text=["21 мм", "17 мм"],
                           textposition="top center",
                           hovertemplate="статья: амплитуда %{x:.1f} мм → > 99 %<extra></extra>"))
    f.update_layout(title=f"Ввод из линака 6 ГэВ в СИЛА-25 (реш. 1, 72 пм): εx = εy = 1 нм, σδ = 5·10⁻⁴, σz = 0,3 мм, "
                          f"{d['n']} частиц, {d['turns']} оборотов, квантовое СИ, ВЧ 8 МВ; начальная амплитуда "
                          f"относительно орбиты после закрытия бампа (точка ввода — βx {tw['betax']:.2f} м)",
                    xaxis_title="начальная амплитуда x, мм", yaxis_title="эффективность", hovermode="closest", **LAY)
    return [(f, 420)]


def fig_bump(d):
    b = d["best"]
    out = []
    rows = []
    for case, rr in d["cases"].items():
        for q in rr:
            rows.append((case, f"{q['dx_mm']:g}", f"{q['amp_sigma']:.3g}", f"{q['amp_um']:.3g}",
                         f"{q['alive_frac'] * 100:.0f} %"))
    kk = ", ".join(f"K{i + 1} s = {k[2]:.2f} м ({b['theta'][i] * 1e3:.2f} мрад)" for i, k in enumerate(b["K"]))
    out.append(table(f"Бамп из 4 кикеров в РЕГУЛЯРНЫХ ячейках реш. 1 (септум — середина промежутка, s = "
                     f"{d['s_sep']:.2f} м): {kk}; бамп задевает {b['n_sect'] if 'n_sect' in b else b['n_sext']} "
                     f"секступоля, max |x| в них {b['x_sext_max'] * 1e3:.2f} мм. Остаток колебаний накопленного пучка "
                     f"после одного прохода бампа (импульс 3 мкс), σ = √(72 пм·βx)",
                     ["случай", "бамп, мм", "остаток, σ", "остаток, мкм", "живых за 1000 об."], rows,
                     [2.2, 0.5, 0.6, 0.6, 0.7], chars=48))
    t = d["transparency"]
    rows = [("одна ошибка кикера K1 / K2 на δ: остаток A/σ = θ·δ·√(β/ε)", f"{t['single_kicker'][0]:.0f}·δ / "
                                                                         f"{t['single_kicker'][1]:.0f}·δ"),
            ("4 кикера, независимые ошибки σ_δ: A_rms/σ", f"{t['per_unit']:.0f}·σ_δ")]
    for k, v in t["rms_at"].items():
        rows.append((f"σ_δ = {float(k) * 100:g} %" + (" (тиратроны EBS)" if k == "0.002" else
                                                      " (IGBT EBS)" if k == "0.0005" else ""), f"{v:.2f}σ"))
    rows.append(("σ_δ для остатка 0,1σ (критерий прозрачности)", f"{t['delta_for_0p1sigma']:.1e}"))
    out.append(table("Прозрачность бампа с оптикой статьи (табл. 2: θ 2,55 / 2,71 мрад при β 7,91 / 6,69 м; ε 72 пм)",
                     ["величина", "итог"], rows, [3, 1.2], chars=80))
    return out


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    fs = []
    for name, fn in (("validate", fig_validate), ("fast", fig_fast), ("siberia", fig_siberia), ("sila_inj", fig_sila),
                     ("bump", fig_bump)):
        d = load(name)
        if d:
            fs += fn(d)
    if not fs:
        raise SystemExit("нет итогов — запустите ramp_check.py")
    for f, _ in fs:                                     # длинные заголовки графиков — с переносом
        t = f.layout.title.text
        if t and "<br>" not in t:
            w = wrap(t)
            f.update_layout(title=w, margin=dict(t=60 + 18 * w.count("<br>")))
    os.makedirs(HTML, exist_ok=True)
    q = os.path.join(HTML, "ramp.html")
    html = ta._assemble(2, "подъём", "SynchrotronSim — подъём энергии и несколько машин в одном опыте",
                        "инструмент 14: энергия ядра на ходу, огибающая с СИ, рассогласование (FSE) и вихревые токи, "
                        "цепочка источник → канал → кольцо", fs)
    with open(q, "w", encoding="utf-8") as f:
        f.write(html)
    print(f"→ {q}")


if __name__ == "__main__":
    main()
