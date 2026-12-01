# -*- coding: utf-8 -*-
"""HTML-отчёт инструмента 15: импеданс и вейки, неустойчивости, посгустковая ОС, ионы (collective_check.py,
collective_elegant.py, ions_check.py). Значения под курсором.

    py -3.14 collective_report.py      # → workspace/results/html/collective.html
"""
import json
import math
import os
import sys

import numpy as np
import plotly.graph_objects as go

import traj_analyzer as ta
from ramp_report import table, wrap

OUT = os.path.join("workspace", "results", "collective")
OUT_I = os.path.join("workspace", "results", "ions")
HTML = os.path.join("workspace", "results", "html")
PAL = ["#2a6fdb", "#e0612c", "#2e9e5b", "#b04fc4", "#c9a227", "#5a6a7a", "#1aa3a3", "#a33b3b"]
LAY = dict(margin=dict(l=70, r=20, t=60, b=50))


def load(d, name):
    p = os.path.join(d, f"{name}.json")
    return json.load(open(p, encoding="utf-8")) if os.path.exists(p) else None


def rel(a, b):
    return f"{(a / b - 1):+.1e}" if b else "—"


def fig_validate(v):
    c = v["conventions"]
    rows = [("фактор потерь k∥ гауссова сгустка: частотная область / временная (резонатор 20 ГГц)",
             f"{c['k_loss'][0]:.4e} / {c['k_loss'][1]:.4e} В/Кл ({rel(*c['k_loss'])})"),
            ("фактор удара k⊥: частотная / временная (поперечный резонатор)",
             f"{c['k_y_bbr'][0]:.4e} / {c['k_y_bbr'][1]:.4e} ({rel(*c['k_y_bbr'])})"),
            ("k⊥ резистивной стенки: частотная / временная / аналитика A·Γ(¼)/(2√(2πσ))",
             f"{c['k_y_rw'][0]:.4e} / {c['k_y_rw'][1]:.4e} / {c['k_y_rw'][2]:.4e}"),
            (f"вейк резистивной стенки суммой {v['rw_poles']['n']} экспонент на [T_ВЧ, 300·T0]: макс. отн. ошибка",
             f"{v['rw_poles']['max_rel_err']:.1e}")]
    for q in v["cb"]:
        rows.append((f"многосгустковая RW ({q['plane']}), жёсткие сгустки, 200 мА, мода {q['mode']}: рост по полюсам / по "
                     f"импедансу / трекинг",
                     f"{q['growth_poles']:.2f} / {q['growth_impedance']:.2f} / {q['growth_tracking']:.2f} 1/с "
                     f"({rel(q['growth_tracking'], q['growth_poles'])})"))
    for q in v["haissinski"]:
        h, t = q["haissinski"], q["tracking"]
        rows.append((f"Хаиссински с продольным BBR ≡ трекинг, {q['Ib_mA']:g} мА: σt, центр",
                     f"{h[1] * 1e12:.3f} / {t[1] * 1e12:.3f} пс; {h[0] * 1e12:+.3f} / {t[0] * 1e12:+.3f} пс"))
    for q in v["mode0"]:
        rows.append((f"сдвиг частоты моды 0 при {q['Ib_mA']:g} мА: трекинг / −Q·k⊥/(4π·E/e)",
                     f"{q['tracking']:+.4e} / {q['theory']:+.4e} ({rel(q['tracking'], q['theory'])})"))
    for q in v["feedback"]:
        rows.append((f"посгустковая ОС g = {q['gain']} 1/м (FIR 5 отводов, задержка 1 об.): декремент за оборот — "
                     f"трекинг / точная петля / малое усиление g·β/2",
                     f"{q['decrement_tracking']:.6f} / {q['decrement_exact']:.6f} / {q['decrement_small_gain']:.5f}"))
    return [table("Сверки коллективного трекера (СИЛА-26, сосредоточенная карта из ядра)", ["проверка", "итог"], rows,
                  [3, 1.6], chars=80)]


def fig_elegant(e):
    rows = []
    for q in e["long"]:
        el, us = q["elegant"], q["ours"]
        rows.append((f"{q['Ib_mA']:g}", f"{el['sigma_t'] * 1e12:.3f} / {us['sigma_t'] * 1e12:.3f}",
                     f"{el['sigma_delta']:.4e} / {us['sigma_delta']:.4e}",
                     f"{el['dt_center'] * 1e12:+.3f} / {us['center'] * 1e12:+.3f}"))
    out = [table(f"elegant (ILMATRIX + SREFFECTS + RFCA + ZLONGIT) против SynchrotronSim: продольный BBR Rs = "
                 f"{e['zl']['Rs'] / 1e3:.1f} кОм на {e['zl']['fr'] / 1e9:g} ГГц, Q = 1",
                 ["ток, мА", "σt, пс (elegant / наш)", "σδ (elegant / наш)", "сдвиг центра, пс"], rows)]
    T0 = 1110.0886397769054 / 299792458.0

    def win(a, lo=3.0, hi=1000.0):
        """Скорость на чистом экспоненциальном участке 3…1000 начальных (обе программы одинаково); ниже — затухание
        по всей записи."""
        a = np.asarray(a, float); t = np.arange(len(a)) * 10 * T0
        m = (a > lo * a[0]) & (a < hi * a[0])
        if m.sum() < 5:
            return float(np.polyfit(t, np.log(a), 1)[0])
        i = np.flatnonzero(m); i = np.arange(i[0], i[-1] + 1)
        return float(np.polyfit(t[i], np.log(a[i]), 1)[0])
    rows = []
    for q in e["tmci"]:
        if "trace_elegant" not in q:
            continue
        ge, gu = win(q["trace_elegant"]), win(q["trace_ours"])
        rows.append((f"{q['Ib_mA']:g}", f"{ge:+.0f}", f"{gu:+.0f}", f"{gu / ge - 1:+.1%}"))
    if rows:
        out.append(table(f"elegant (ILMATRIX + SREFFECTS + RFCA + ZLONGIT + ZTRANSVERSE) против SynchrotronSim: "
                         f"вертикальная одиночного сгустка, ξ = 0, поперечный BBR {e['zt']['Rs'] / 1e6:g} МОм/м на "
                         f"{e['zt']['fr'] / 1e9:g} ГГц (β {e['zt']['beta']:.2f} м), 10 тыс. частиц; скорость роста "
                         f"амплитуды центроида на участке 3…1000 начальных (ниже порога — затухание)",
                         ["ток, мА", "elegant, 1/с", "SynchrotronSim, 1/с", "разница"], rows))
        f = go.Figure()
        for k, q in enumerate([q for q in e["tmci"] if q["Ib_mA"] in (0.1, 0.2, 0.5, 1.1)]):
            n = np.arange(len(q["trace_elegant"])) * 10
            f.add_trace(go.Scatter(x=n, y=q["trace_elegant"], mode="lines", name=f"elegant {q['Ib_mA']:g} мА",
                                   line=dict(color=PAL[k], width=2, dash="dot"),
                                   hovertemplate="оборот %{x}<br>%{y:.3g} мкм<extra>elegant</extra>"))
            f.add_trace(go.Scatter(x=n, y=q["trace_ours"], mode="lines", name=f"SynchrotronSim {q['Ib_mA']:g} мА",
                                   line=dict(color=PAL[k], width=1.3),
                                   hovertemplate="оборот %{x}<br>%{y:.3g} мкм<extra>SynchrotronSim</extra>"))
        f.update_layout(title="Амплитуда центроида (удар 1 мкм): elegant — пунктир, SynchrotronSim — сплошные; в карте "
                              "для сверки нет ADTS и апертуры, поэтому рост выше порога не насыщается",
                        xaxis_title="оборот", yaxis_title="амплитуда, мкм", yaxis_type="log", hovermode="closest",
                        **LAY)
        out.append((f, 400))
    return out


def fig_long(d):
    out = []
    for key, ttl, scale, yl in (("sigma", "Длина сгустка σt (трекинг — точки, Хаиссински — линии)", 1e12, "σt, пс"),
                                ("sigma_delta", "Энергоразброс σδ: рост — микроволновая неустойчивость", 1.0, "σδ")):
        f = go.Figure()
        for k, (zn, rows) in enumerate(d["runs"].items()):
            I = [q["Ib_mA"] for q in rows]
            col = PAL[k]
            if key == "sigma":
                f.add_trace(go.Scatter(x=I, y=[q["haissinski"]["sigma"] * scale for q in rows], mode="lines",
                                       name=f"Хаиссински |Z/n| = {zn} Ом", line=dict(color=col, width=1.5, dash="dot"),
                                       hovertemplate="%{x} мА<br>%{y:.2f} пс<extra>Хаиссински</extra>"))
                f.add_trace(go.Scatter(x=I, y=[q["tracking"]["sigma"] * scale for q in rows], mode="markers+lines",
                                       name=f"трекинг |Z/n| = {zn} Ом", marker=dict(size=7, color=col),
                                       line=dict(color=col, width=2),
                                       hovertemplate="%{x} мА<br>%{y:.2f} пс<extra>трекинг</extra>"))
            else:
                f.add_trace(go.Scatter(x=I, y=[q["tracking"]["sigma_delta"] for q in rows], mode="markers+lines",
                                       name=f"|Z/n| = {zn} Ом", marker=dict(size=7, color=col), line=dict(color=col),
                                       error_y=dict(type="data", array=[q["tracking"]["sigma_delta_std"] for q in rows],
                                                    visible=True, thickness=1),
                                       hovertemplate="%{x} мА<br>σδ %{y:.4e}<extra></extra>"))
        if key == "sigma_delta":
            f.add_hline(y=d["ring"]["sigma_delta"], line=dict(color=PAL[5], dash="dash", width=1))
        f.update_layout(title=ttl, xaxis_title="ток сгустка, мА", yaxis_title=yl, xaxis_type="log",
                        hovermode="closest", **LAY)
        out.append((f, 380))
    rows = []
    for zn, rr in d["runs"].items():
        thr = None
        for q in rr:
            if q["tracking"]["sigma_delta"] > 1.02 * d["ring"]["sigma_delta"]:
                thr = q["Ib_mA"]
                break
        rows.append((zn, f"{thr:g}" if thr else "> " + f"{rr[-1]['Ib_mA']:g}", f"{d['boussard_mA'][zn]:.3f}"))
    out.insert(0, table("Продольная одиночного сгустка, СИЛА-26: порог микроволновой (σδ выше естественного на 2 %); "
                        "ток в равномерном заполнении 200 мА / 1296 = 0,154 мА",
                        ["|Z/n| эфф., Ом", "порог трекинга, мА", "оценка Буссара, мА"], rows))
    return out


def tmci_threshold(rows, factor=3.0):
    """Порог: наименьший ток, при котором максимум амплитуды центроида превысил начальную в factor раз, а в конце
    амплитуда больше начальной (иначе — переходный всплеск)."""
    for q in rows:
        a = np.array(q["amp_trace"])
        if a.max() > factor * a[0] and a[-1] > a[0]:
            return q["Ib_mA"]
    return None


def fig_tmci(d):
    f = go.Figure()
    rows_t = []
    for k, (xi, rows) in enumerate(d["runs"].items()):
        name = "проектный (6,8 / 9,0)" if xi == "design" else xi
        g = [max(q["amp_trace"]) / q["amp_trace"][0] for q in rows]
        f.add_trace(go.Scatter(x=[q["Ib_mA"] for q in rows], y=g, mode="lines+markers", name=f"ξ = {name}",
                               marker=dict(size=7, color=PAL[k]), line=dict(color=PAL[k]),
                               hovertemplate="%{x} мА<br>max/начальная %{y:.3g}<extra>ξ = " + str(name) + "</extra>"))
        thr = tmci_threshold(rows)
        rows_t.append((f"ξ = {name}", f"{thr:g}" if thr else f"> {rows[-1]['Ib_mA']:g}",
                       f"{max(max(q['amp_trace']) for q in rows):.3g}"))
    f.add_hline(y=1.0, line=dict(color=PAL[5], dash="dash", width=1))
    f.update_layout(title=wrap(f"Вертикальная одиночного сгустка (TMCI / head-tail), СИЛА-26: наибольшая амплитуда "
                               f"центроида за 3000 оборотов к начальной (удар 1 мкм; 20 тыс. макрочастиц, излучение, "
                               f"квантовый шум, продольный BBR); k_y,эфф = {d['k_y']:.3e} В/Кл — наклон частоты "
                               f"{d['slope_y_per_mA'] * 1e3:.2f}·10⁻³/мА"),
                    xaxis_title="ток сгустка, мА", yaxis_title="max амплитуда / начальная", yaxis_type="log",
                    hovermode="x unified", **LAY)
    out = [table("Порог неустойчивости одиночного сгустка по вертикали (рост амплитуды > 3× и к концу записи больше "
                 "начальной); равномерное заполнение 200 мА — 0,154 мА на сгусток; EBS: замер 0,44 мА при ξ = 0",
                 ["хроматизм", "порог, мА", "наибольшая амплитуда, мкм"], rows_t)]
    out.append((f, 420))
    return out


def fig_cb(d):
    th = d["theory"]
    rows = [(pl, f"{q['mode']}", f"{q['growth']:.1f}", f"{q['tau_ms']:.2f}", f"{q['tau_turns']:.0f}",
             f"{q['rad_damping']:.1f}") for pl, q in th.items()]
    out = [table(f"Многосгустковая неустойчивость от резистивной стенки (кольцо Cu Ø22 мм + 38 камер ИД ±2,4 мм), "
                 f"{d['I0'] * 1e3:g} мА в {d['M']} сгустках, жёсткие сгустки (линейная теория)",
                 ["плоскость", "мода", "рост, 1/с", "τ, мс", "τ, оборотов", "затухание СИ, 1/с"], rows)]
    rows = [(k, f"{q['growth_y']:+.1f}", f"{q['growth_x']:+.1f}") for k, q in d["runs"].items()]
    out.append(table("Трекинг 1296 сгустков: скорость роста самой неустойчивой моды (жёсткие — без синхротронного "
                     "движения и квантового шума; остальные — 24 макрочастицы на сгусток, ВЧ, излучение, шум)",
                     ["случай", "рост y, 1/с", "рост x, 1/с"], rows))
    f = go.Figure()
    for k, (xi, q) in enumerate(d["runs"].items()):
        f.add_trace(go.Scatter(x=q["turn"], y=q["mode_y_um"], mode="lines", name=f"{xi} (рост {q['growth_y']:+.0f} 1/с)",
                               line=dict(color=PAL[k], width=1.5),
                               hovertemplate="оборот %{x}<br>мода y %{y:.3g} мкм<extra></extra>"))
    f.update_layout(title="Амплитуда самой неустойчивой вертикальной моды", xaxis_title="оборот",
                    yaxis_title="мода y, мкм", yaxis_type="log", hovermode="closest", **LAY)
    out.append((f, 380))
    return out


def mode_rate(turn, a, T0, floor=1e-3):
    """Скорость моды [1/с]: рост — по второй половине; спад — от начала, пока амплитуда выше численного пола
    (max(floor·a0, 10·уровень хвоста записи))."""
    a = np.abs(np.asarray(a, float)); t = np.asarray(turn, float) * T0
    if a[-1] >= a[0]:
        h = len(a) // 2
        return float(np.polyfit(t[h:], np.log(a[h:]), 1)[0])
    lvl = max(floor * a[0], 10 * float(np.median(a[-len(a) // 4:])))
    m = a > lvl
    k = len(a) if m.all() else max(int(np.argmin(m)), 3)
    return float(np.polyfit(t[:k], np.log(a[:k]), 1)[0])


def fig_fb(d):
    T0 = 1110.0886397769054 / 299792458.0
    rows = []
    for q in d["runs"]:
        rate = mode_rate(q["turn"], q["mode_um"], T0) if q["noise_um"] == 0 else None
        rows.append((f"{q['noise_um']:g}", f"{q['gain']:g}", f"{q['damping_fb']:.0f}",
                     f"{q['net_expected']:+.0f}", f"{rate:+.0f}" if rate is not None else "—",
                     f"{q['rms_um']:.3g}", f"{q['rms_kick_urad'] * 1e3:.3g}"))
    out = [table(f"Посгустковая ОС по вертикали против RW-неустойчивости (200 мА, ξ = 0 — худший случай; рост моды "
                 f"{d['growth_theory']:.0f} 1/с, излучение {d['rad']:.0f} 1/с), FIR 5 отводов на νy, задержка 1 об., "
                 f"удар ≤ 2 мкрад; σy пучка {d['sigma_y_um']:.2f} мкм",
                 ["шум пикапа, мкм", "g, 1/м", "затухание ОС (точная петля), 1/с", "ожидание, 1/с",
                  "трекинг (мода), 1/с", "СКО центроидов, мкм", "СКО удара, нрад"], rows)]
    f = go.Figure()
    for k, q in enumerate([q for q in d["runs"] if q["noise_um"] == 0.0]):
        f.add_trace(go.Scatter(x=q["turn"], y=q["mode_um"], mode="lines", name=f"g = {q['gain']:g}",
                               line=dict(color=PAL[k], width=1.5),
                               hovertemplate="оборот %{x}<br>%{y:.3g} мкм<extra></extra>"))
    f.update_layout(title="Амплитуда неустойчивой моды с ОС (без шума пикапа)", xaxis_title="оборот",
                    yaxis_title="мода y, мкм", yaxis_type="log", hovermode="closest", **LAY)
    out.append((f, 360))
    return out


def fig_ions_validate(v):
    c = v["cpp_vs_py"]
    rows = [("таблица поля гаусса (шаг 0,05σ) против Бассетти–Эрскина по wofz, ±12σ: макс. отн. ошибка",
             f"{v['table_rel_err']:.1e}"),
            ("вне таблицы (10–50σ) — мультипольный ряд гаусса против Бассетти–Эрскина", f"{v['far_field_rel_err']:.1e}"),
            (f"C++ ≡ Python-эталон: 40 сгустков × 3 оборота, ионов {c['n_ions'][0]}/{c['n_ions'][1]}: удары / состояние",
             f"{c['kick_max_abs']:.1e} рад (масштаб {c['kick_scale']:.1e}) / {c['state_max_abs']:.1e} (отн.)"),
            ("баланс импульсов за пролёт: Σw·A·m_p·Δv = −N_e·γ·m_e·c·Δx'", f"{v['momentum_balance_rel']:.1e}")]
    for q in v["ion_frequency"]:
        rows.append((f"частота пробного иона A = {q['A']:g} в цуге: трекинг / точная карта кик–дрейф / гладкое "
                     f"приближение (Calvey для распределённых ионов — ×√(2/3))",
                     f"{q['measured'] / 1e6:.3f} / {q['map_exact'] / 1e6:.3f} / {q['smooth'] / 1e6:.3f} МГц"))
    cm = v["critical_mass"]
    rows.append((f"критическая масса A_c = {cm['Ay']:.1f}: рост малой амплитуды пробного иона за 300 пролётов при "
                 f"A/A_c = " + " / ".join(f"{q['A_over_Ac']:g}" for q in cm["runs"]), " / ".join(f"×{q['growth']:.3g}" for q in cm["runs"])))
    ps = v["pressure_scaling"]
    rows.append(("рост FBII (200 мА без щелей, CO, 1 точка) при 1 и 2 нТорр: скорость max√Jy на участке 0,1–3√εy, "
                 "1/оборот; τ_c по ln A ∝ √t, оборотов — ОСВЕДОМИТЕЛЬНО: зависимость от давления слабее линейной "
                 "(SOLEIL: ∝ P), на этом участке ~P^0,3",
                 f"{ps[0]['growth_per_turn']:.2e} / {ps[1]['growth_per_turn']:.2e}; τ_c "
                 f"{ps[0].get('tau_c_turns') or float('nan'):.0f} / {ps[1].get('tau_c_turns') or float('nan'):.0f}"))
    if ps[0].get("tau_c_rz_turns"):
        rows.append(("линейная теория Раубенгеймера–Циммермана без разброса частот ионов, τ_c (цуг во всё кольцо, "
                     "1296 сгустков) — неприменима: даёт наносекунды", f"{ps[0]['tau_c_rz_turns'] * 3.7e-6 * 1e9:.1f} нс"))
    return [table("Ионы: сверки", ["проверка", "итог"], rows, [3, 1.6], chars=80)]


def fig_ions_sila(d):
    rows = []
    for q in d["runs"]:
        g = q["growth"]
        rows.append((q["tag"], f"{q['n_bunches']}", f"{q['A_crit'][1]:.0f}",
                     f"{1 / g:.0f}" if g > 1e-6 else "нет роста", f"{q['max_Jy'][-1]:.3g}", f"{q['ions'][-1]:.3g}"))
    out = [table("Быстрая ионная неустойчивость, СИЛА-26 (weak-strong, 5 точек, εy = 0,1·εx)",
                 ["случай", "сгустков", "A_c,y (точка 0)", "время роста, об.", "max √Jy в конце, √εy", "ионов"],
                 rows, [3, 0.6, 0.7, 0.8, 0.9, 0.7], chars=60)]
    f = go.Figure()
    for k, q in enumerate(d["runs"]):
        f.add_trace(go.Scatter(x=q["turn"], y=q["max_Jy"], mode="lines", name=q["tag"],
                               line=dict(color=PAL[k % len(PAL)], width=1.4),
                               hovertemplate="оборот %{x}<br>%{y:.3g} √εy<extra>" + q["tag"] + "</extra>"))
    f.update_layout(title="Наибольшая вертикальная амплитуда сгустков √Jy/√εy", xaxis_title="оборот",
                    yaxis_title="√Jy / √εy", yaxis_type="log", hovermode="closest", **LAY)
    out.append((f, 460))
    return out


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    fs = []
    for d, name, fn in ((OUT, "validate", fig_validate), (OUT, "elegant", fig_elegant), (OUT, "long", fig_long),
                        (OUT, "tmci", fig_tmci), (OUT, "cb", fig_cb), (OUT, "fb", fig_fb),
                        (OUT_I, "validate", fig_ions_validate), (OUT_I, "sila", fig_ions_sila)):
        x = load(d, name)
        if x:
            fs += fn(x)
    if not fs:
        raise SystemExit("нет итогов — запустите collective_check.py / ions_check.py")
    for f, _ in fs:
        t = f.layout.title.text
        if t and "<br>" not in t:
            w = wrap(t)
            f.update_layout(title=w, margin=dict(t=60 + 18 * w.count("<br>")))
    os.makedirs(HTML, exist_ok=True)
    q = os.path.join(HTML, "collective.html")
    html = ta._assemble(26, "коллективные", "SynchrotronSim — импеданс, неустойчивости, посгустковая ОС, ионы",
                        "инструмент 15: вейки и импеданс на сосредоточенной карте, сверка с elegant, многосгустковая "
                        "неустойчивость, посгустковая ОС, быстрая ионная неустойчивость", fs)
    with open(q, "w", encoding="utf-8") as f:
        f.write(html)
    print(f"→ {q}")


if __name__ == "__main__":
    main()
