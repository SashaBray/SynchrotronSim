# -*- coding: utf-8 -*-
"""HTML-отчёт опытов с временными возбудителями (excite.py): ADTS и RDT по пооборотным данным, AC-диполь,
отклик на модуляцию фазы ВЧ (CBM0), джиттер от шума фазы, петля фазы ВЧ, RF-KO. Значения под курсором.

    py -3.14 excite_report.py                    # все найденные итоги → workspace/results/html/excite_sila26.html
    py -3.14 excite_report.py --exp adts,rdt     # выбранные
"""
import argparse
import json
import math
import os
import sys

import numpy as np
import plotly.graph_objects as go

import traj_analyzer as ta

OUT = os.path.join("workspace", "results", "excite")
HTML = os.path.join("workspace", "results", "html")
PAL = ["#2a6fdb", "#e0612c", "#2e9e5b", "#b04fc4", "#c9a227", "#5a6a7a", "#d43d6b", "#1f9aa5"]
HOV = dict(hovermode="closest")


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


def g(v, fmt="{:.4g}"):
    return "—" if v is None or (isinstance(v, float) and not math.isfinite(v)) else fmt.format(v)


# ---------------------------------------------------------------- ADTS
def figs_adts(d):
    out = []
    keys = ("dnux/dJx", "dnuy/dJx", "dnux/dJy", "dnuy/dJy")
    rows = []
    nsl = d.get("nsl", 5)
    ex = d.get("normal_form_exact") or {}
    pc = lambda a, b: g((a / b - 1) * 100 if a and b else None, "{:+.2f} %")
    for k in keys:
        t, nf, nx = d["tbt"].get(k), d["normal_form"].get(k), ex.get(k)
        rows.append((k + ", 1/м", g(t), g(nf), pc(t, nf), g(nx), pc(t, nx)))
    out.append(table(f"ADTS: пооборотные данные ({d['turns']} об., {nsl} срезов) против нормальной формы 4-го порядка",
                     ["коэффициент", "TbT (NAFF, наклон у J = 0)", f"НФ, срезы ядра ({nsl})", "TbT / НФ − 1",
                      "НФ, точные тела", "TbT / НФ − 1"],
                     rows, [1.6, 1.3, 1.3, 1, 1.3, 1]))
    if ex:
        out.append(table("Почему два столбца нормальной формы", ["вариант", "что это"],
                         [(f"срезы ядра ({nsl})", "та же машина, что трекается: тела магнитов — срезовый интегратор "
                           "ядра над рядами (slices=\"ring\")"),
                          ("точные тела", f"предел nsl → ∞ (паспорт при 40 срезах); отличие от трекинга при {nsl} "
                           "срезах — ошибка срезов сильных DQ (∝ 1/nsl⁴); при 40 срезах трекинг сходится к ней до 0,11 %")],
                         [1, 5]))
    el = d.get("elegant") or {}
    if el:
        out.append(table("Примечание: аналитика elegant (twiss_output, compute_driving_terms) для реш. 26 к сверке не годна",
                         ["величина elegant", "значение", "почему не годна"],
                         [("dnux/dJx", g(el.get("dnux/dJx")), "ноль при ADTS трекинга 2,9·10⁵ — elegant не видит нелинейных элементов"),
                          ("h10200", g(el.get("h10200")), "на четыре порядка больше модели и трекинга"),
                          ("h21000", g(el.get("h21000")), "в 2,4 раза больше TbT и модели (2,2)")], [1, 1, 4]))
    for pl, key in (("x", "Jx"), ("y", "Jy")):
        R = [r for r in d["rows"] if r["plane"] == pl and r["alive"]]
        J = np.array([r[key] for r in R])
        f = go.Figure()
        for i, nu in enumerate(("nux", "nuy")):
            v = np.array([r[nu] for r in R])
            f.add_trace(go.Scatter(x=J * 1e9, y=v, mode="markers", name=f"{nu} — TbT", marker=dict(size=8, color=PAL[i]),
                                   hovertemplate="J = %{x:.3f} нм<br>ν = %{y:.6f}<extra>" + nu + "</extra>",
                                   yaxis="y" if nu == "nux" else "y2"))
            k = f"d{nu}/dJ{pl}"
            nf = d["normal_form"].get(k)
            if nf is not None and len(J):
                jj = np.linspace(0, J.max(), 30)
                f.add_trace(go.Scatter(x=jj * 1e9, y=v[0] - nf * J[0] + nf * jj, mode="lines", name=f"{nu} — нормальная форма",
                                       line=dict(color=PAL[i], dash="dot", width=1.5), hoverinfo="skip",
                                       yaxis="y" if nu == "nux" else "y2"))
        f.update_layout(title=f"ν(J{pl}): удар по {pl}", xaxis_title=f"J{pl}, нм (действие)", yaxis_title="νx (дробная)",
                        yaxis2=dict(title="νy (дробная)", overlaying="y", side="right"), **HOV,
                        margin=dict(l=60, r=60, t=40, b=50))
        out.append((f, 380))
    return out


# ---------------------------------------------------------------- RDT
def figs_rdt(d):
    out = []
    amps = d["amps"]
    rows = []
    for r in d["table"]:
        rows.append((r["name"], *[g(r.get(f"tbt_f_{a[0]}")) for a in amps], g(r["model_f"]),
                     g(r.get("tbt_h")), g(r["model_h"])))
    head = ["RDT"] + [f"|f| TbT, x={a[0]} y={a[1]} мм" for a in amps] + ["|f| модель (1-й порядок)", "|h| TbT",
                                                                         "|h| модель"]
    out.append(table("RDT у плоскости наблюдения: линии пооборотного спектра против первого порядка модели, м^(−1/2)",
                     head, rows, [1] + [1.2] * (len(head) - 1)))
    m = d["meas"][1]
    for pl in ("x", "y"):
        L = np.array(m[f"lines_{pl}"]); ids = m[f"ids_{pl}"]
        lab = [("(" + ",".join(str(q) for q in i[:2]) + ")") if i else "?" for i in ids]
        f = go.Figure(go.Bar(x=L[:, 0], y=L[:, 1], width=0.0025, marker_color=PAL[0 if pl == "x" else 1],
                             text=lab, textposition="outside", customdata=lab,
                             hovertemplate="ν = %{x:.6f}<br>|A| = %{y:.3e}<br>линия %{customdata}<extra></extra>"))
        f.update_layout(title=f"Спектр z_{pl} (x={m['ax_mm']} мм, y={m['ay_mm']} мм): линии (a, b) = a·νx + b·νy",
                        xaxis_title="частота, доля оборота", yaxis_title="|A|, √м", yaxis_type="log", **HOV,
                        margin=dict(l=60, r=20, t=40, b=50))
        out.append((f, 360))
    return out


# ---------------------------------------------------------------- AC-диполь
def figs_acdipole(d):
    out = []
    rows = [(f"{v['ramp_turns']}", g(v["driven_mean_um"], "{:.3f}"), g(v["max_rel_err"], "{:.1e}"),
             g(v["rms_rel_err"], "{:.1e}"), g(v["free_mean_um"], "{:.4f}"), g(v["free_over_driven"], "{:.1e}"))
            for v in d["variants"]]
    out.append(table(f"AC-диполь: ν_d = {d['nu_d']:.4f} (νx {d['nux'] % 1:.4f}), θ = {d['theta'] * 1e6:g} мкрад, "
                     f"кикер s = {d['kicker']['s']:.1f} м (βx {d['kicker']['betax']:.1f} м)",
                     ["подъём/спад, об.", "вынужденная, мкм (средн. по BPM)", "max |изм/формула − 1|",
                      "СКО |изм/формула − 1|", "свободная после выключения, мкм", "свободная / вынужденная"], rows))
    v = d["variants"][-1]
    f = go.Figure()
    f.add_trace(go.Scatter(x=v["s_bpm"], y=v["amp_um"], mode="markers", name="трекинг (NAFF на плато)",
                           marker=dict(size=5, color=PAL[0]), hovertemplate="s = %{x:.1f} м<br>%{y:.4f} мкм<extra></extra>"))
    f.add_trace(go.Scatter(x=v["s_bpm"], y=v["model_um"], mode="markers", name="формула (±ν_d)",
                           marker=dict(size=9, symbol="circle-open", color=PAL[1], line=dict(width=1)),
                           hovertemplate="s = %{x:.1f} м<br>%{y:.4f} мкм<extra></extra>"))
    f.update_layout(title="Амплитуда вынужденных колебаний в 400 BPM", xaxis_title="s, м", yaxis_title="мкм", **HOV,
                    margin=dict(l=60, r=20, t=40, b=50))
    out.append((f, 380))
    f = go.Figure()
    for i, v in enumerate(d["variants"]):
        y = np.array(v["x_tbt_bpm0_um"])
        f.add_trace(go.Scatter(x=np.arange(len(y)), y=y, mode="lines", name=f"подъём {v['ramp_turns']} об.",
                               line=dict(width=1, color=PAL[i]),
                               hovertemplate="оборот %{x}<br>x = %{y:.4f} мкм<extra></extra>"))
    f.update_layout(title="x в первом BPM по оборотам: включение, плато, выключение, свободные колебания",
                    xaxis_title="оборот", yaxis_title="x, мкм", **HOV, margin=dict(l=60, r=20, t=40, b=50))
    out.append((f, 380))
    return out


# ---------------------------------------------------------------- CBM0
def figs_cbm0(d):
    out = []
    ft = d["fit"]
    rows = [("f_s, Гц", g(d["fs_hz"], "{:.2f}"), g(ft["fs_hz"], "{:.2f}")),
            ("τ_s, оборотов", g(d["taus_turns"], "{:.0f}"), g(ft["tau_turns"], "{:.0f}")),
            ("амплитуда модуляции фазы", f"{d['A_deg']}°", ""),
            ("BPM с наибольшей |η|", f"строка {d['bpm']}, η = {d['eta_bpm']:.4f} м", ""),
            ("сигнал BPM ∝ |η|·δ на f_s", f"корреляция {d['bpm_pattern']['corr']:.4f}", "")]
    out.append(table("Модуляция фазы ВЧ: резонанс энергии у частоты синхротронных колебаний",
                     ["величина", "матрица оборота 6D", "подгонка по трекингу"], rows, [2, 2, 2]))
    P = d["points"]
    f_ = np.array([p["f_hz"] for p in P]); y = np.array([p["delta_amp"] for p in P])
    ff = np.linspace(f_.min(), f_.max(), 400)
    C, f0, tau = ft["C"], ft["fs_hz"], ft["tau_s"]
    mod = C * ff * f0 ** 2 / np.sqrt((f0 ** 2 - ff ** 2) ** 2 + (ff / (math.pi * tau)) ** 2)
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=f_, y=y * 1e6, mode="markers", name="трекинг: |δ| на частоте модуляции",
                             marker=dict(size=8, color=PAL[0]), hovertemplate="f = %{x:.1f} Гц<br>|δ| = %{y:.3f}·10⁻⁶<extra></extra>"))
    fig.add_trace(go.Scatter(x=ff, y=mod * 1e6, mode="lines", name="осциллятор с затуханием (подгонка)",
                             line=dict(color=PAL[1], width=1.5), hoverinfo="skip"))
    fig.add_vline(x=d["fs_hz"], line=dict(color="#888", dash="dot"), annotation_text="f_s (матрица)")
    fig.update_layout(title=f"|δ|(f) при модуляции фазы ВЧ {d['A_deg']}°", xaxis_title="частота модуляции, Гц",
                      yaxis_title="|δ|, 10⁻⁶", **HOV, margin=dict(l=60, r=20, t=40, b=50))
    out.append((fig, 380))
    bp = d["bpm_pattern"]
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=bp["s"], y=bp["x_amp_um"], mode="markers", name="|x| BPM на f_s (трекинг)",
                             marker=dict(size=5, color=PAL[0]), hovertemplate="s = %{x:.1f} м<br>%{y:.3f} мкм<extra></extra>"))
    fig.add_trace(go.Scatter(x=bp["s"], y=np.abs(bp["eta"]) * bp["delta_amp"] * 1e6, mode="markers", name="|η|·|δ|",
                             marker=dict(size=9, symbol="circle-open", color=PAL[1], line=dict(width=1)),
                             hovertemplate="s = %{x:.1f} м<br>%{y:.3f} мкм<extra></extra>"))
    fig.update_layout(title="Утечка энергетических колебаний в горизонтальные BPM", xaxis_title="s, м",
                      yaxis_title="мкм", **HOV, margin=dict(l=60, r=20, t=40, b=50))
    out.append((fig, 360))
    return out


def figs_jitter(d):
    rows = [("σφ ВЧ", f"{d['sigma_phase_deg']}° в {d['band_hz'][0]:g}–{d['band_hz'][1]:g} Гц"),
            ("σ_τ сгустка, трекинг", f"{d['sim_sigma_t_fs']:.1f} ± {d['sim_sigma_t_fs_spread']:.1f} фс ({len(d['runs'])} реализаций)"),
            ("σ_τ, модель (спектр × отклик осциллятора)", f"{d['pred_sigma_t_fs']:.1f} фс"),
            ("σ_τ, если бы сгусток точно следовал фазе", f"{d['pred_no_resonance_fs']:.1f} фс"),
            ("σ_δ, трекинг", f"{d['sim_sigma_delta']:.2e}")]
    out = [table("Шум фазы ВЧ → джиттер момента прихода и энергии", ["величина", "значение"], rows, [2, 3])]
    f = go.Figure()
    for i, r in enumerate(d["runs"][:3]):
        y = np.array(r["t_trace_fs"])
        f.add_trace(go.Scatter(x=np.arange(len(y)) * 20, y=y, mode="lines", name=f"реализация {r['seed']}",
                               line=dict(width=1, color=PAL[i]), hovertemplate="оборот %{x}<br>%{y:.1f} фс<extra></extra>"))
    f.update_layout(title="Отклонение момента прихода сгустка", xaxis_title="оборот", yaxis_title="фс", **HOV,
                    margin=dict(l=60, r=20, t=40, b=50))
    out.append((f, 360))
    return out


def figs_phaseloop(d):
    rows = [(g(r["gain"], "{:g}"), g(r["tau_turns"], "{:.0f}"), g(r.get("tau_pred"), "{:.0f}"),
             g(r["taus_matrix"], "{:.0f}")) for r in d["runs"]]
    out = [table(f"Петля фазы ВЧ: обновление каждые {d['period_turns']} об., δ₀ = {d['delta0']:g}; удар −g·δ за оборот",
                 ["усиление g", "τ огибающей δ, об. (трекинг)", "ожидание 1/(g/2 + 1/τ_s)", "τ_s без петли (матрица)"],
                 rows)]
    f = go.Figure()
    for i, r in enumerate(d["runs"]):
        y = np.array(r["delta_trace"])
        f.add_trace(go.Scatter(x=np.arange(len(y)) * 5, y=y * 1e4, mode="lines", name=f"g = {r['gain']:g}",
                               line=dict(width=1, color=PAL[i]), hovertemplate="оборот %{x}<br>δ = %{y:.3f}·10⁻⁴<extra></extra>"))
    f.update_layout(title="Синхротронные колебания с петлёй фазы и без", xaxis_title="оборот", yaxis_title="δ, 10⁻⁴",
                    **HOV, margin=dict(l=60, r=20, t=40, b=50))
    out.append((f, 380))
    return out


def figs_rfko(d):
    rows = [(g(r["theta"] * 1e6, "{:g}"), g(r["lost_frac"] * 100, "{:.0f} %"), g(r["final_rms_x_um"], "{:.1f}"))
            for r in d["runs"]]
    out = [table(f"RF-KO: свип {d['f_sweep_hz'][0] / 1e3:.2f} → {d['f_sweep_hz'][1] / 1e3:.2f} кГц за {d['sweep_turns']} об. "
                 f"(νx {d['nux']:.4f} ± 0,02), частиц в пучке: {d['n_particles']}, камеры установки",
                 ["θ, мкрад", "потеряно", "СКО x в конце, мкм"], rows)]
    for key, ttl, yl in (("alive", "Доля живых частиц", "доля"), ("rms_x_um", "СКО x пучка", "мкм")):
        f = go.Figure()
        for i, r in enumerate(d["runs"]):
            y = np.array(r[key], float)
            f.add_trace(go.Scatter(x=np.arange(len(y)) * 10, y=y, mode="lines", name=f"θ = {r['theta'] * 1e6:g} мкрад",
                                   line=dict(width=1.2, color=PAL[i]), hovertemplate="оборот %{x}<br>%{y:.4g}<extra></extra>"))
        f.update_layout(title=ttl, xaxis_title="оборот", yaxis_title=yl, **HOV, margin=dict(l=60, r=20, t=40, b=50))
        out.append((f, 340))
    w = d.get("wide")
    if w:
        rows = [(g(r["theta"] * 1e6, "{:g}"), g(r["lost_frac"] * 100, "{:.0f} %"),
                 g(float(np.median(r["nu_drive_at_loss"])) if r["nu_drive_at_loss"] else None, "{:.4f}"))
                for r in w["runs"]]
        out.append(table(f"RF-KO, широкий свип ν = {w['nu_span'][0]:.3f} → {w['nu_span'][1]:.3f} за {w['sweep_turns']} об.",
                         ["θ, мкрад", "потеряно", "медиана частоты удара в момент потери"], rows))
        f = go.Figure()
        for i, r in enumerate(w["runs"]):
            y = np.array(r["alive"], float)
            f.add_trace(go.Scatter(x=np.arange(len(y)) * 10, y=y, mode="lines", name=f"θ = {r['theta'] * 1e6:g} мкрад",
                                   line=dict(width=1.2, color=PAL[i]), hovertemplate="оборот %{x}<br>%{y:.3f}<extra></extra>"))
        f.update_layout(title="Широкий свип: доля живых частиц", xaxis_title="оборот", yaxis_title="доля", **HOV,
                        margin=dict(l=60, r=20, t=40, b=50))
        out.append((f, 320))
    return out


BUILD = dict(adts=figs_adts, rdt=figs_rdt, acdipole=figs_acdipole, cbm0=figs_cbm0, jitter=figs_jitter,
             phaseloop=figs_phaseloop, rfko=figs_rfko)


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    ap = argparse.ArgumentParser(description="HTML-отчёт excite.py")
    ap.add_argument("--exp", default="all")
    ap.add_argument("--out", default=os.path.join(HTML, "excite_sila26.html"))
    a = ap.parse_args()
    names = list(BUILD) if a.exp == "all" else a.exp.split(",")
    figs, got = [], []
    for nm in names:
        d = load(nm)
        if d is None:
            continue
        got.append(nm)
        figs.extend(BUILD[nm](d))
    if not figs:
        raise SystemExit(f"нет итогов в {OUT} — запустите excite.py")
    os.makedirs(os.path.dirname(a.out), exist_ok=True)
    html = ta._assemble(26, "возбудители", "SynchrotronSim — временные возбудители, решётка 26",
                        "опыты: " + ", ".join(got), figs)
    with open(a.out, "w", encoding="utf-8") as f:
        f.write(html)
    print(f"→ {a.out}")


if __name__ == "__main__":
    main()
