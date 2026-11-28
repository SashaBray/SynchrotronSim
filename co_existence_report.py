# -*- coding: utf-8 -*-
"""HTML-отчёт опыта «существование замкнутой орбиты при ошибках» (co_existence.py) в сравнении с APS-U.

  py -3.14 co_existence_report.py [--raw workspace/results/co_existence_exp26.csv]
                                  [--boot workspace/results/co_existence_exp26_boot.csv] [--out …html]

Панели (номера рисунков — Sajaev, PRAB 22, 040102, 2019):
  • условия опыта и отличия от APS-U;
  • доля машин с замкнутой орбитой от доли допусков f (≈ рис. 2) + бутстрап (протяжка, подъём секступолей,
    гомотопия, объединение);
  • СКО орбиты от f; бета-биения от СКО орбиты (≈ рис. 3 слева); ДА от СКО орбиты (≈ рис. 3 справа);
    медианная ДА от f (≈ рис. 4); тюны машин с орбитой;
  • таблица бутстрапа: доли успеха, орбита после, нагрузка корректоров.
"""
import argparse
import csv
import os
import sys

import numpy as np
import plotly.graph_objects as go

import traj_analyzer as ta

RES = os.path.join("workspace", "results")
C = ta.COLORS
APSU_TEXT = [(0.5, 10.0), (1.0, 0.0)]                          # рис. 2 APS-U — числа, названные в тексте статьи


def load(path):
    if not path or not os.path.exists(path):
        return []
    out = []
    for r in csv.DictReader(open(path, encoding="utf-8"), delimiter=";"):
        d = {}
        for k, v in r.items():
            if v in (None, ""):
                continue
            try:
                d[k] = float(v)
            except ValueError:
                d[k] = v
        out.append(d)
    return out


def by_frac(rows):
    fr = sorted({r["frac"] for r in rows})
    return fr, {f: [r for r in rows if r["frac"] == f] for f in fr}


def col(rr, k):
    return np.array([r[k] for r in rr if k in r and np.isfinite(r[k])], float)


def pct(rr, k):
    v = [r.get(k, 0.0) for r in rr if k in r or k.startswith("raw_")]
    return 100.0 * sum(v) / len(v) if v else float("nan")


def _table(header, cells, title, widths=None, fill=None):
    """fill — цвет фона по строкам (список), иначе белый."""
    fig = go.Figure(go.Table(
        columnwidth=widths,
        header=dict(values=[f"<b>{h}</b>" for h in header], fill_color="#eef3f8", align="left",
                    font=dict(size=12)),
        cells=dict(values=cells, align="left", fill_color=[fill] * len(cells) if fill else "white",
                   font=dict(size=12), height=24)))
    fig.update_layout(title=title, margin=dict(l=10, r=10, t=40, b=10))
    return fig


def fig_conditions(raw, boot, meta):
    n_f = len({r["frac"] for r in raw}); n_s = len(raw) // max(1, n_f)
    rows = [
        ("Машина", "APS-U: 6 ГэВ, 1104 м, 41 пм, ν 95,12/36,12, αc 3,7·10⁻⁵",
         f"СИЛА реш. {meta.get('lattice', 26)}: 6 ГэВ, 1110 м, 42 пм, ν 95,230/33,397, αc 5,1·10⁻⁵"),
        ("Ошибки (СКО, f = 1)", "опоры 100 мкм (концы), элементы на опоре 30 мкм; поле диполей и квадруполей 10⁻³; "
         "крены диполей, квадруполей, секступолей 0,4 мрад", "те же (workspace/tables/element_errors_apsu.csv); "
         "октуполи — как секступоли; DQ — как диполь+квадруполь"),
        ("Распределение", "гаусс, обрезка 2σ", "гаусс, обрезка 2σ"),
        ("Опоры", "по чертежам: концы опоры случайно, магниты по прямой", "по промежуткам > 0,3 м (204 опоры, 5 на "
         "ячейку; длина 0,2–11 м) — предположение до КД; магниты по прямой между концами + наклон"),
        ("Многомодульные магниты", "—", "модули DL (5), DQ2C (2), SBM (2) — одно тело: один розыгрыш"),
        ("Ондуляторы", "камеры ИД как апертура", "полюса закрыты (5 мм), собственных ошибок нет"),
        ("Машин", "100 на долю (разд. II), 200 в наладке", f"{n_s} на долю, {n_f} долей"
         + (f"; бутстрап — {len(boot)} машин" if boot else "")),
        ("Поиск орбиты", "замкнутая орбита elegant", "Ньютон с нуля (4D, δ = 0), невязка оборота < 10⁻⁹ м; "
         "устойчивость — |cos μ| < 1"),
        ("ДА", "медиана по машинам", f"по осям ±x, ±y от орбиты, {int(meta.get('turns', 512))} об., первые "
         f"{int(meta.get('da_seeds', 30))} машин доли; потеря: серии без коррекции, бутстрап и LOCO — |x|,|y| > 50 мм "
         "(счёт до камер ядра), серии с временем жизни и приборами — камеры apertures.csv (Ø 22 мм, ИД ±9 × ±2,4 мм); "
         "идеал — с камерами"),
        ("Наладка", "BPM со смещениями 0,5 мм и шумом; корректоры ≤ 160–300 мкрад; секступоли выключены, затем подъём; "
         "LOCO по измеренной ORM (шум, калибровка 5 %), все квадруполи + 4 скью на сектор",
         "BPM — выходы всех магнитов без ошибок; пределов корректоров нет (нагрузка в таблице); подъём секступолей "
         "с коррекцией тюнов (дублеты QF1/QD2); LOCO по ORM без шума: 322 квадруполя + 81 скью-обмотка, 24 корр. × "
         "400 BPM"),
    ]
    return _table(["", "APS-U (Sajaev 2019)", "SynchrotronSim"], [list(t) for t in zip(*rows)],
                  "Условия опыта и отличия от APS-U", widths=[1.1, 3, 3.6])


def fig_existence(raw, boot):
    fr, g = by_frac(raw)
    fig = go.Figure()
    found = [pct(g[f], "raw_found") for f in fr]; stable = [pct(g[f], "raw_stable") for f in fr]
    n = [len(g[f]) for f in fr]
    fig.add_trace(go.Scatter(x=fr, y=found, mode="lines+markers", name="орбита найдена (Ньютон с нуля)",
                             line=dict(color=C[0], width=2), marker=dict(size=7), customdata=n,
                             hovertemplate="f = %{x:.2f}<br>орбита у %{y:.0f} % из %{customdata} машин<extra></extra>"))
    fig.add_trace(go.Scatter(x=fr, y=stable, mode="lines+markers", name="и движение около неё устойчиво",
                             line=dict(color=C[0], width=1.4, dash="dot"), marker=dict(size=6, symbol="circle-open"),
                             customdata=n, hovertemplate="f = %{x:.2f}<br>устойчиво у %{y:.0f} %<extra></extra>"))
    if boot:
        bf, bg = by_frac(boot)
        for k, name, c, dash in (("thread_ok", "протяжка + SVD", C[2], "solid"),
                                 ("sext_ok", "подъём секступолей с нуля (рецепт APS-U)", C[3], "solid"),
                                 ("homo_ok", "гомотопия по ошибке (численный приём)", C[4], "dash"),
                                 ("union_ok", "объединение всех", "#333333", "dot")):
            y = [pct([r for r in bg[f] if k in r], k) for f in bf]
            nn = [sum(1 for r in bg[f] if k in r) for f in bf]
            if not any(nn):
                continue
            fig.add_trace(go.Scatter(x=bf, y=y, mode="lines+markers", name=name, customdata=nn,
                                     line=dict(color=c, width=2, dash=dash), marker=dict(size=7),
                                     hovertemplate="f = %{x:.2f}<br>" + name + ": %{y:.0f} % из %{customdata}<extra></extra>"))
    fig.add_trace(go.Scatter(x=[a for a, _ in APSU_TEXT], y=[b for _, b in APSU_TEXT], mode="markers+text",
                             name="APS-U без коррекции (числа из текста, рис. 2)", marker=dict(size=11, symbol="x",
                                                                                              color=C[1]),
                             text=["10 %", "0 %"], textposition="top center",
                             hovertemplate="APS-U: f = %{x}, орбита у %{y} %<extra></extra>"))
    fig.add_trace(go.Scatter(x=[1.0], y=[95.0], mode="markers+text", name="APS-U после полной наладки (95 % из 200)",
                             marker=dict(size=11, symbol="star", color=C[1]), text=["95 %"], textposition="middle left",
                             hovertemplate="APS-U: полная наладка — 95 % машин<extra></extra>"))
    fig.update_layout(title="Доля машин с замкнутой орбитой от масштаба ошибок (≈ рис. 2 APS-U)",
                      xaxis_title="доля допусков f (1 = опоры 100 мкм, элементы 30 мкм, поле 10⁻³, крен 0,4 мрад)",
                      yaxis_title="машин с орбитой, %", yaxis_range=[-3, 105], hovermode="closest",
                      legend=dict(orientation="h", y=-0.22, x=0))
    ta._grid(fig)
    return fig


def _band(fig, x, rr_list, key, scale, name, color):
    med = [np.median(col(rr, key)) * scale if col(rr, key).size else None for rr in rr_list]
    q1 = [np.percentile(col(rr, key), 25) * scale if col(rr, key).size else None for rr in rr_list]
    q3 = [np.percentile(col(rr, key), 75) * scale if col(rr, key).size else None for rr in rr_list]
    nn = [col(rr, key).size for rr in rr_list]
    fig.add_trace(go.Scatter(x=x, y=med, mode="lines+markers", name=name, line=dict(color=color, width=2),
                             marker=dict(size=6), customdata=np.c_[q1, q3, nn],
                             hovertemplate="f = %{x:.2f}<br>медиана %{y:.3g}<br>квартили %{customdata[0]:.3g}…"
                                           "%{customdata[1]:.3g}<br>машин %{customdata[2]}<extra>" + name + "</extra>"))
    fig.add_trace(go.Scatter(x=list(x) + list(x)[::-1], y=q3 + q1[::-1], fill="toself", mode="lines",
                             line=dict(width=0), fillcolor=color, opacity=0.15, hoverinfo="skip", showlegend=False))


def fig_orbit_vs_f(raw):
    fr, g = by_frac(raw)
    fig = go.Figure()
    _band(fig, fr, [g[f] for f in fr], "raw_orb_x", 1e3, "СКО x в BPM", C[0])
    _band(fig, fr, [g[f] for f in fr], "raw_orb_y", 1e3, "СКО y в BPM", C[1])
    fig.update_layout(title="Искажение замкнутой орбиты без коррекции (машины, где орбита есть; полоса — квартили)",
                      xaxis_title="доля допусков f", yaxis_title="СКО орбиты, мм", yaxis_type="log")
    ta._grid(fig)
    return fig


def fig_vs_orbit(raw, kx, ky, title, ytitle, scale, ylog=False, ref=None):
    fig = go.Figure()
    ok = [r for r in raw if "raw_orb_x" in r]
    for k, name, c in ((kx, "x", C[0]), (ky, "y", C[1])):
        rr = [r for r in ok if k in r]
        if not rr:
            continue
        x = np.array([r["raw_orb_x"] for r in rr]) * 1e3; y = np.array([r[k] for r in rr]) * scale
        fr = np.array([r["frac"] for r in rr])
        fig.add_trace(go.Scattergl(x=x, y=y, mode="markers", name=f"{name}: машины", customdata=fr,
                                   marker=dict(size=5, color=c, opacity=0.45),
                                   hovertemplate="СКО орбиты x %{x:.3f} мм<br>%{y:.3g}<br>f = %{customdata:.2f}<extra>"
                                                 + name + "</extra>"))
        if x.size >= 6:                                       # медиана по логарифмическим корзинам орбиты
            edges = np.quantile(x, np.linspace(0, 1, min(9, x.size // 5) + 1))
            xc, yc = [], []
            for a, b in zip(edges[:-1], edges[1:]):
                m = (x >= a) & (x <= b)
                if m.sum() >= 3:
                    xc.append(float(np.median(x[m]))); yc.append(float(np.median(y[m])))
            fig.add_trace(go.Scatter(x=xc, y=yc, mode="lines+markers", name=f"{name}: медиана",
                                     line=dict(color=c, width=2.4), marker=dict(size=8, symbol="diamond"),
                                     hovertemplate="орбита %{x:.3f} мм<br>медиана %{y:.3g}<extra>" + name + "</extra>"))
    if ref:
        ref(fig)
    fig.update_layout(title=title, xaxis_title="СКО замкнутой орбиты x в BPM, мм", yaxis_title=ytitle,
                      xaxis_type="log", yaxis_type="log" if ylog else "linear")
    ta._grid(fig)
    return fig


def _apsu_da_ref(fig):
    fig.add_trace(go.Scatter(x=[1.0, 1.0], y=[0, 1.0], mode="lines", name="APS-U: орбита > 1 мм ⇒ ДА < 1 мм",
                             line=dict(color=C[1], width=1.5, dash="dash"),
                             hovertemplate="APS-U (текст): при СКО орбиты > 1 мм ДА < 1 мм<extra></extra>"))


def fig_da_vs_f(raw):
    fr, g = by_frac(raw)
    fig = go.Figure()
    for k, name, c in (("raw_da_xp", "+x", C[0]), ("raw_da_xm", "−x", C[2]), ("raw_da_yp", "+y", C[1]),
                       ("raw_da_ym", "−y", C[4])):
        _band(fig, fr, [g[f] for f in fr], k, 1e3, f"ДА {name}", c)
    fig.update_layout(title="Медианная ДА машин с орбитой от доли допусков (≈ рис. 4 APS-U; полоса — квартили)",
                      xaxis_title="доля допусков f", yaxis_title="ДА, мм")
    ta._grid(fig)
    return fig


def fig_tunes(raw, ideal=(95.230, 33.397)):
    fig = go.Figure()
    rr = [r for r in raw if "raw_nux" in r]
    if rr:
        fr = np.array([r["frac"] for r in rr])
        fig.add_trace(go.Scattergl(x=[r["raw_nux"] % 1 for r in rr], y=[r["raw_nuy"] % 1 for r in rr],
                                   mode="markers", name="машины с орбитой", customdata=np.c_[fr, [r["seed"] for r in rr]],
                                   marker=dict(size=6, color=fr, colorscale="Viridis", showscale=True,
                                               colorbar=dict(title="f", x=1.0, len=0.8)),
                                   hovertemplate="νx %{x:.4f}, νy %{y:.4f}<br>f = %{customdata[0]:.2f}, seed "
                                                 "%{customdata[1]:.0f}<extra></extra>"))
    fig.add_trace(go.Scatter(x=[ideal[0] % 1], y=[ideal[1] % 1], mode="markers", name="проект",
                             marker=dict(size=13, symbol="star", color=C[1]),
                             hovertemplate="проект νx %{x:.3f}, νy %{y:.3f}<extra></extra>"))
    fig.add_shape(type="line", x0=0.5, x1=0.5, y0=0, y1=1, line=dict(color="#999", width=1, dash="dot"))
    fig.add_shape(type="line", x0=0, x1=1, y0=0.5, y1=0.5, line=dict(color="#999", width=1, dash="dot"))
    fig.add_shape(type="line", x0=0, x1=1, y0=0, y1=1, line=dict(color="#bbb", width=1, dash="dot"))
    fig.update_layout(title="Дробные тюны машин с орбитой (пунктир — полуцелые и νx = νy)",
                      xaxis_title="дробная часть νx", yaxis_title="дробная часть νy",
                      xaxis_range=[0, 1], yaxis_range=[0, 1],
                      legend=dict(orientation="h", y=-0.18, x=0))
    ta._grid(fig)
    return fig


def fig_linear_orbit(boot, meta):
    """Орбита линейной машины (секступоли и октуполи выключены, без коррекции) в серединах ИД и в BPM — против
    оценки APS-U по коэффициентам усиления: 7 мм (x) и 4 мм (y) СКО в ИД при f = 1, линейно по f."""
    bf, bg = by_frac(boot)
    fig = go.Figure()
    _band(fig, bf, [bg[f] for f in bf], "lin_id_x", 1e3, "СИЛА: x в серединах ИД", C[0])
    _band(fig, bf, [bg[f] for f in bf], "lin_id_y", 1e3, "СИЛА: y в серединах ИД", C[1])
    _band(fig, bf, [bg[f] for f in bf], "lin_orb_x", 1e3, "СИЛА: x в BPM", C[2])
    _band(fig, bf, [bg[f] for f in bf], "lin_orb_y", 1e3, "СИЛА: y в BPM", C[4])
    xs = [0.0, 1.0]
    fig.add_trace(go.Scatter(x=xs, y=[0, 7.0], mode="lines", name="APS-U: x в ИД (оценка 7 мм при f = 1)",
                             line=dict(color=C[0], width=1.5, dash="dash"),
                             hovertemplate="APS-U x: %{y:.2f} мм при f = %{x:.2f}<extra></extra>"))
    fig.add_trace(go.Scatter(x=xs, y=[0, 4.0], mode="lines", name="APS-U: y в ИД (оценка 4 мм при f = 1)",
                             line=dict(color=C[1], width=1.5, dash="dash"),
                             hovertemplate="APS-U y: %{y:.2f} мм при f = %{x:.2f}<extra></extra>"))
    b = meta.get("b_id")
    note = (f"β в серединах ИД: СИЛА {b[0]:.2f}/{b[1]:.2f} м, APS-U 5,0/1,9 м (орбита ∝ √β)" if b else "")
    fig.update_layout(title="Орбита ЛИНЕЙНОЙ машины без коррекции (секступоли и октуполи выключены) — сверка с "
                            "оценкой APS-U" + (f"<br><sup>{note}</sup>" if note else ""),
                      xaxis_title="доля допусков f", yaxis_title="СКО орбиты, мм",
                      legend=dict(orientation="h", y=-0.22, x=0))
    ta._grid(fig)
    return fig


def fig_boot_table(boot):
    bf, bg = by_frac(boot)

    def p(rr, k):
        v = [r[k] for r in rr if k in r]
        return f"{100 * sum(v) / len(v):.0f} % ({int(sum(v))}/{len(v)})" if v else "—"

    def med(rr, k, s, fmt="{:.0f}"):
        v = col(rr, k)
        return fmt.format(np.median(v) * s) if v.size else "—"

    cells = [[f"{f:.2f}" for f in bf], [str(len(bg[f])) for f in bf],
             [p(bg[f], "raw_found") for f in bf], [p(bg[f], "thread_ok") for f in bf],
             [p(bg[f], "sext_ok") for f in bf], [p(bg[f], "homo_ok") for f in bf],
             [p(bg[f], "real_ok") for f in bf], [p(bg[f], "union_ok") for f in bf],
             [f"{med(bg[f], 'sext_orb_x', 1e6)}/{med(bg[f], 'sext_orb_y', 1e6)}" for f in bf],
             [f"{med(bg[f], 'sext_kx_rms', 1e6)}/{med(bg[f], 'sext_ky_rms', 1e6)}" for f in bf],
             [f"{med(bg[f], 'sext_kx_max', 1e6)}/{med(bg[f], 'sext_ky_max', 1e6)}" for f in bf],
             [f"{med(bg[f], 'sext_bb_x', 100)}/{med(bg[f], 'sext_bb_y', 100)}" for f in bf],
             [p([r for r in bg[f] if r.get("sext_ok")], "sext_stable") for f in bf],
             [f"{med(bg[f], 'sext_da_xp', 1e3, '{:.2f}')}/{med(bg[f], 'sext_da_yp', 1e3, '{:.2f}')}" for f in bf]]
    return _table(["f", "машин", "орбита сразу", "протяжка+SVD", "подъём секст.+тюн", "гомотопия", "реализуемые",
                   "объединение", "орбита после, мкм x/y", "корр. СКО, мкрад x/y", "корр. макс, мкрад x/y",
                   "биения Δβ/β, % x/y", "устойчивы", "ДА +x/+y, мм"], cells,
                  "Бутстрап: доля машин, где орбита возвращена (медианы — по подъёму секступолей)")


def fig_loco_table(lc):
    """LOCO после подъёма секступолей: невязка ORM, ручки, биения и ДА до → после (медианы по машинам)."""
    bf, bg = by_frac(lc)

    def med(rr, k, s, fmt="{:.1f}"):
        v = col(rr, k)
        return fmt.format(np.median(v) * s) if v.size else "—"

    def arrow(rr, a, b, s, fmt="{:.1f}"):
        return f"{med(rr, a, s, fmt)} → {med(rr, b, s, fmt)}"

    def pct(rr, k):
        v = [r[k] for r in rr if k in r]
        return f"{100 * sum(v) / len(v):.0f} % ({int(sum(v))}/{len(v)})" if v else "—"
    cells = [[f"{f:.2f}" for f in bf], [str(len(bg[f])) for f in bf],
             [pct(bg[f], "loco_ok") for f in bf],
             [arrow(bg[f], "loco_rel_m0", "loco_rel_m", 100) for f in bf],
             [arrow(bg[f], "loco_rel_c0", "loco_rel_c", 100) for f in bf],
             [f"{med(bg[f], 'loco_dk_rms', 100, '{:.2f}')} / {med(bg[f], 'loco_dk_max', 100, '{:.1f}')}" for f in bf],
             [f"{arrow(bg[f], 'sext_bb_x', 'loco_bb_x', 100)}" for f in bf],
             [f"{arrow(bg[f], 'sext_bb_y', 'loco_bb_y', 100)}" for f in bf],
             [f"{arrow(bg[f], 'sext_da_xp', 'loco_da_xp', 1e3, '{:.2f}')}" for f in bf],
             [f"{arrow(bg[f], 'sext_da_yp', 'loco_da_yp', 1e3, '{:.2f}')}" for f in bf],
             [f"{med(bg[f], 'loco_kx_max', 1e6, '{:.0f}')}/{med(bg[f], 'loco_ky_max', 1e6, '{:.0f}')}" for f in bf],
             [pct([r for r in bg[f] if r.get("loco_ok")], "loco_stable") for f in bf]]
    return _table(["f", "машин", "LOCO прошёл", "невязка ORM диаг., %", "связь ORM, %", "|Δk₁/k₁| СКО/макс, %",
                   "биения x, %", "биения y, %", "ДА +x, мм", "ДА +y, мм", "корр. макс, мкрад x/y", "устойчивы"],
                  cells, "Коррекция оптики (LOCO: квадруполи + скью-обмотки) после подъёма секступолей — "
                         "до → после, медианы", widths=[0.5, 0.6, 1, 1.2, 1.1, 1.1, 1, 1, 1, 1, 1.1, 1])


def fig_stages(raw, boot, lc, ideal_da=None, lf=None):
    """Медианная ДА по этапам наладки от f: без коррекции (машины с орбитой), после орбиты (подъём секступолей
    + тюн), после LOCO; пунктир — идеальная машина."""
    fig = go.Figure()
    for rows, key, name, c, dash in ((raw, "raw", "без коррекции (машины с орбитой)", C[5], "dot"),
                                     (boot or lc, "sext", "после орбиты + тюна", C[2], "dash"),
                                     (lc, "loco", "после LOCO", C[3], "solid"),
                                     (lf or lc, "sorb", "после орбиты по секступолям + LOCO", C[4], "solid")):
        if not rows or not any(f"{key}_da_xp" in r for r in rows):
            continue
        fr_, g = by_frac(rows)
        for pl, sym in (("x", "circle"), ("y", "diamond")):
            k = f"{key}_da_{pl}p"
            y = [np.median(col(g[f], k)) * 1e3 if col(g[f], k).size else None for f in fr_]
            nn = [col(g[f], k).size for f in fr_]
            fig.add_trace(go.Scatter(x=fr_, y=y, mode="lines+markers", name=f"ДА +{pl}: {name}", customdata=nn,
                                     line=dict(color=c, width=2 if pl == "x" else 1.4, dash=dash),
                                     marker=dict(size=7, symbol=sym),
                                     hovertemplate="f = %{x:.2f}<br>медиана %{y:.2f} мм<br>машин %{customdata}"
                                                   "<extra>" + f"+{pl}, {name}" + "</extra>"))
    if ideal_da:
        for v, pl in ((ideal_da[0], "x"), (ideal_da[2], "y")):
            fig.add_trace(go.Scatter(x=[0, 1], y=[v * 1e3, v * 1e3], mode="lines", name=f"идеал +{pl} (с камерами)",
                                     line=dict(color="#777", width=1, dash="dot" if pl == "x" else "dashdot"),
                                     hovertemplate=f"идеальная машина +{pl}: " + "%{y:.2f} мм<extra></extra>"))
    fig.update_layout(title="ДА по этапам наладки (медиана по машинам)", xaxis_title="доля допусков f",
                      yaxis_title="ДА, мм", legend=dict(orientation="h", y=-0.22, x=0))
    ta._grid(fig)
    return fig


APSU_LIFE = {"после подъёма секступолей (рис. 16)": (0.08, 0.26), "после коррекции орбиты (рис. 18)": (0.28, 0.5)}


def fig_sorb_table(lc):
    """Орбита, нацеленная на секступоли (+ LOCO с той же целью) против штатной: орбита в секступолях, биения, ДА,
    время жизни Тушека — медианы по машинам."""
    bf, bg = by_frac(lc)

    def med(rr, k, s_, fmt="{:.2f}"):
        v = col(rr, k)
        return fmt.format(np.median(v) * s_) if v.size else "—"

    def ar(rr, a, b, s_, fmt="{:.2f}"):
        return f"{med(rr, a, s_, fmt)} → {med(rr, b, s_, fmt)}"
    cells = [[f"{f:.2f}" for f in bf],
             [f"{sum(r.get('sorb_ok', 0) for r in bg[f]):.0f}/{sum(1 for r in bg[f] if 'sorb_ok' in r)}" for f in bf],
             [f"{med(bg[f], 'sorb_sx', 1e6, '{:.0f}')}/{med(bg[f], 'sorb_sy', 1e6, '{:.0f}')}" for f in bf],
             [ar(bg[f], "loco_orb_x", "sorb_orb_x", 1e6, "{:.0f}") for f in bf],
             [ar(bg[f], "loco_bb_x", "sorb_bb_x", 100, "{:.1f}") + " / " + ar(bg[f], "loco_bb_y", "sorb_bb_y", 100, "{:.1f}")
              for f in bf],
             [ar(bg[f], "loco_da_xp", "sorb_da_xp", 1e3) for f in bf],
             [ar(bg[f], "loco_da_yp", "sorb_da_yp", 1e3) for f in bf],
             [ar(bg[f], "loco_life_h", "sorb_life_h", 1) for f in bf],
             [f"{med(bg[f], 'sorb_kx_max', 1e6, '{:.0f}')}/{med(bg[f], 'sorb_ky_max', 1e6, '{:.0f}')}" for f in bf]]
    return _table(["f", "прошло", "орбита в секст. после, мкм x/y", "орбита в BPM x: LOCO → секст., мкм",
                   "биения x / y, %", "ДА +x, мм", "ДА +y, мм", "время жизни, ч", "корр. макс, мкрад x/y"], cells,
                  "Орбита по секступолям + LOCO с той же целью (после штатного LOCO) — медианы, штатный → нацеленный",
                  widths=[0.4, 0.5, 1.1, 1.2, 1.6, 1, 1, 1, 1])


def fig_diag_table(lf, variants):
    """Оракул (орбита на выходе каждого элемента, кик = уставка) против реальных приборов (--diag: 400 BPM со
    смещением 500 → 30 мкм после BBA, калибровки 5 %, шум, предел корректоров) на тех же машинах — медианы по
    прошедшим машинам. variants — [(подпись, строки серии --diag)], например BBA после подъёма секступолей и до
    него (--bba-at 0). Строка на вариант; этап BBA — только у варианта, где он отдельный (BBA после подъёма).
    «Прошло» — орбита есть И машина устойчива по собственным модам (на неустойчивой пучок не живёт)."""
    sets = [("оракул", lf)] + list(variants)
    fs = sorted(set().union(*({r["frac"] for r in rr} for _, rr in sets)))
    stages = (("sext", "подъём секступолей"), ("bba", "BBA + доводка"), ("loco", "LOCO"),
              ("sorb", "орбита по секст. + LOCO"))

    def med(rr, k, s_, fmt):
        v = col(rr, k)
        return fmt.format(np.median(v) * s_) if v.size else "—"

    def pair(rr, kx, ky, s_, fmt):
        return f"{med(rr, kx, s_, fmt)}/{med(rr, ky, s_, fmt)}"

    rows, fill, grp = [], [], 0
    for f in fs:
        for st, name in stages:
            first = True
            for lab, rr in sets:
                g = [r for r in rr if r["frac"] == f]
                if not g or (st == "bba" and not any("bba_ok" in r for r in g)):
                    continue                                   # оракул без BBA; --bba-at < 1 — BBA внутри подъёма
                ok = [r for r in g if r.get(f"{st}_found", 0) and r.get(f"{st}_stable", 0)]
                sx = ("sorb_sx", "sorb_sy") if st == "sorb" else (f"{st}_sext_x", f"{st}_sext_y")
                diag = any(f"{st}_sat" in r for r in g)
                cal = any(f"{st}_cal_gx" in r for r in g)
                rows.append([f"{f:.2f}" if first else "", name if first else "", lab,
                             f"{len(ok)}/{len(g)}",
                             pair(ok, f"{st}_orb_x", f"{st}_orb_y", 1e6, "{:.0f}"),
                             pair(ok, *sx, 1e6, "{:.0f}"),
                             pair(ok, f"{st}_bb_x", f"{st}_bb_y", 100, "{:.1f}"),
                             pair(ok, f"{st}_da_xp", f"{st}_da_yp", 1e3, "{:.2f}"),
                             med(ok, f"{st}_life_h", 1, "{:.3f}") if st == "sorb" else "",
                             (f"{med(ok, f'{st}_cal_gx', 100, '{:.1f}')}/{med(ok, f'{st}_cal_ex', 100, '{:.1f}')}"
                              if cal else "—"),
                             med(ok, f"{st}_sat", 100, "{:.1f}") if diag else "—"])
                fill.append("#f6f8fb" if grp % 2 else "white")
                first = False
            grp += 1
    cells = [list(c) for c in zip(*rows)] if rows else [[] for _ in range(11)]
    return _table(["f", "этап", "приборы", "прошло", "орбита в BPM x/y, мкм", "орбита в секст. x/y, мкм",
                   "биения x/y, %", "ДА +x/+y, мм", "время жизни, ч", "калибровка после: BPM/корр., %",
                   "корр. на пределе, %"], cells,
                  "Оракул против реальных приборов — те же машины, медианы по прошедшим (орбита и ДА — истинные; "
                  "калибровка — остаток |ĝ−g|, |ê−e| из 5 %;<br>«прошло» — орбита есть и машина устойчива по "
                  "собственным модам; BBA до подъёма — BBA при выключенных секступолях, отдельного этапа нет)",
                  widths=[0.35, 1.2, 1.15, 0.55, 1.0, 1.0, 0.9, 0.9, 0.7, 1.0, 0.65], fill=fill)


FT_STEPS = (("first", "1-й оборот"), ("stitch", "сшивка"), ("balance", "баланс"), ("bba", "BBA"), ("ramp", "подъём"),
            ("rf", "ВЧ"), ("store", "300 об."))


def fig_ft_table(sets):
    """Режим первого оборота (first_turn.py): по варианту и доле f — сколько машин прошло каждый шаг, остаток
    траекторного BBA (истина, медиана СКО по 400 BPM), ошибка фазы ВЧ, энергия запасённого минус ввода, выстрелов.
    sets — [(подпись, строки, префикс колонок: "" — first_turn.py, "ft_" — co_existence --boot beam)]."""
    rows, fill, grp = [], [], 0
    for lab, rr, p in sets:
        for f in sorted({r["frac"] for r in rr}):
            g = [r for r in rr if r["frac"] == f]
            cells = []
            for st, _ in FT_STEPS:
                k = f"{p}{st}_ok"
                cells.append(f"{sum(1 for r in g if r.get(k) == 1)}/{len(g)}" if any(k in r for r in g) else "—")
            bx, by = col(g, f"{p}bba_rms_x" if not p else "ft_bba_x"), col(g, f"{p}bba_rms_y" if not p else "ft_bba_y")
            pe = np.abs(col(g, "phase_err_deg" if not p else "ft_phase_err"))
            dd = np.array([r["delta_s"] - r["delta_inj"] for r in g if "delta_s" in r and np.isfinite(r["delta_s"])
                           and abs(r["delta_s"]) < 0.1])
            sh = col(g, f"{p}shots")
            rows.append([lab, f"{f:.2f}", *cells,
                         f"{np.median(bx) * 1e6:.0f}/{np.median(by) * 1e6:.0f}" if bx.size else "—",
                         f"{np.median(pe):.2f}" if pe.size else "—",
                         f"{np.median(dd) * 1e4:.1f}" if dd.size else "—",
                         f"{np.median(sh):.0f}" if sh.size else "—"])
            fill.append("#f6f8fb" if grp % 2 else "white")
        grp += 1
    cells = [list(c) for c in zip(*rows)] if rows else [[] for _ in range(6 + len(FT_STEPS))]
    return _table(["вариант", "f", *[n for _, n in FT_STEPS], "BBA x/y, мкм", "фаза ВЧ, °", "δs − δввод, 10⁻⁴",
                   "выстрелов"], cells,
                  "Режим первого оборота: живой пучок по показаниям BPM (шаги SC/pySC; прошло шаг / машин; BBA — "
                  "остаток нуля датчика относительно центра опоры по истине;<br>фаза — ошибка найденной фазы ВЧ "
                  "относительно синхронной; δs − δввод — энергия запасённого минус энергия ввода)",
                  widths=[1.4, 0.4] + [0.55] * len(FT_STEPS) + [0.8, 0.6, 0.7, 0.6], fill=fill)


def fig_life(lc, meta, variants=()):
    """Время жизни Тушека по машинам (функция распределения) против APS-U (рис. 16, 18: 10-й процентиль и медиана).
    variants — [(подпись, строки серии --diag)]: их линии штрихом."""
    fig = go.Figure()
    bf, bg = by_frac(lc)
    extra = [(by_frac(v)[1], "sorb_life_h", f"приборы, {lab}", dash)
             for (lab, v), dash in zip(variants, ("dash", "dashdot", "longdash")) if v]
    k = 0
    for f in bf:
        for src, key, name, dash in ((bg, "loco_life_h", "LOCO", "solid"), (bg, "sorb_life_h", "секст. орбита + LOCO", "dot"),
                                     *extra):
            if f not in src:
                continue
            v = np.sort(col(src[f], key))
            if not v.size:
                continue
            y = np.arange(1, v.size + 1) / v.size
            fig.add_trace(go.Scatter(x=v, y=y, mode="lines+markers", name=f"f = {f:.2f}: {name} ({v.size} машин)",
                                     line=dict(color=C[k % len(C)], width=2, dash=dash, shape="hv"),
                                     marker=dict(size=6),
                                     hovertemplate="время жизни %{x:.3f} ч<br>доля машин ≤ %{y:.2f}<extra></extra>"))
        k += 1
    for i, (name, (p10, med)) in enumerate(APSU_LIFE.items()):
        fig.add_trace(go.Scatter(x=[p10, med], y=[0.1, 0.5], mode="markers", name=f"APS-U {name}",
                                 marker=dict(size=12, symbol="x" if i == 0 else "star", color=C[1]),
                                 hovertemplate="APS-U: %{x} ч при доле %{y}<extra></extra>"))
    il = meta.get("ideal_life_h")
    if il:
        fig.add_trace(go.Scatter(x=[il, il], y=[0, 1], mode="lines", name=f"идеальная машина {il:.2f} ч",
                                 line=dict(color="#777", width=1, dash="dash"),
                                 hovertemplate="идеал: %{x:.2f} ч<extra></extra>"))
    note = meta.get("touschek_note") or ""
    fig.update_layout(title="Время жизни Тушека по машинам (≈ рис. 16, 18 APS-U)" + (f"<br><sup>{note}</sup>" if note else ""),
                      xaxis_title="время жизни, ч", yaxis_title="доля машин", xaxis_type="log",
                      legend=dict(orientation="h", y=-0.22, x=0))
    ta._grid(fig)
    return fig


def build(raw, boot, meta, lc=None, lf=None, variants=(), ft_sets=()):
    figs = [(fig_conditions(raw, boot, meta), 580), (fig_existence(raw, boot), 640)]
    if boot:
        figs.append((fig_boot_table(boot), 170 + 52 * len({r["frac"] for r in boot})))
        if any("lin_id_x" in r for r in boot):
            figs.append((fig_linear_orbit(boot, meta.get("boot_meta", {})), 560))
    if lc:
        figs.append((fig_loco_table(lc), 170 + 52 * len({r["frac"] for r in lc})))
        figs.append((fig_stages(raw, boot, lc, meta.get("ideal_da"), lf), 560))
    lf = lf or []
    if any("sorb_ok" in r for r in lf):
        figs.append((fig_sorb_table(lf), 170 + 52 * len({r["frac"] for r in lf})))
    variants = [(lab, v) for lab, v in variants if v]
    ft_sets = [t for t in ft_sets if t[1]]
    if ft_sets:
        ff = fig_ft_table(ft_sets)
        figs.append((ff, 150 + 27 * (len(ff.data[0].cells.values[0]) + 2)))
    if variants:
        fd = fig_diag_table(lf, variants)
        figs.append((fd, 150 + 27 * (len(fd.data[0].cells.values[0]) + 2)))
    if any("loco_life_h" in r or "sorb_life_h" in r for r in lf):
        figs.append((fig_life(lf, dict(meta.get("life_meta", {}), **{k: meta[k] for k in ("ideal_life_h",) if k in meta}),
                              variants), 560))
    figs += [(fig_orbit_vs_f(raw), 420),
             (fig_vs_orbit(raw, "raw_bb_x", "raw_bb_y", "Бета-биения от искажения орбиты (≈ рис. 3 слева)",
                           "СКО Δβ/β, %", 100, ylog=True), 440),
             (fig_vs_orbit(raw, "raw_da_xp", "raw_da_yp", "ДА от искажения орбиты (≈ рис. 3 справа)", "ДА, мм", 1e3,
                           ref=_apsu_da_ref), 440),
             (fig_da_vs_f(raw), 420), (fig_tunes(raw), 520)]
    n = len(raw); fo = sum(r.get("raw_found", 0) for r in raw)
    title = "SynchrotronSim — опыт APS-U: существование замкнутой орбиты при ошибках установки"
    sub = (f"решётка {meta.get('lattice', 26)} · {n} машин без коррекции (орбита у {fo:.0f})"
           + (f" · бутстрап {len(boot)} машин" if boot else "") + (f" · LOCO {len(lc)} машин" if lc else "")
           + (f" · Тушек {sum(1 for r in lf if 'sorb_life_h' in r or 'loco_life_h' in r)} машин" if lf else "")
           + "".join(f" · приборы ({lab}) {len(v)} машин" for lab, v in variants)
           + " · эталон: V. Sajaev, PRAB 22, 040102 (2019)")
    html = ta._assemble(meta.get("lattice", 26), "co", title, sub, figs)
    return html.replace(f"Анализ траектории {meta.get('lattice', 26)}·co", "Опыт APS-U: существование орбиты")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--lattice", type=int, default=26)
    ap.add_argument("--raw", default=None)
    ap.add_argument("--boot", default=None, help="CSV бутстрапа (несколько — через запятую; по умолч. все "
                                                   "co_existence_exp{N}_boot*.csv)")
    ap.add_argument("--loco", default=None, help="CSV серии с LOCO (по умолч. co_existence_exp{N}_loco.csv)")
    ap.add_argument("--life", default=None, help="CSV серии с орбитой по секступолям и временем жизни Тушека "
                                                   "(по умолч. co_existence_exp{N}_life.csv)")
    ap.add_argument("--diag-life", default=None, help="CSV той же цепочки с реальными приборами, BBA после подъёма "
                                                       "секступолей (--diag; по умолч. co_existence_exp{N}_life_diag.csv)")
    ap.add_argument("--diag-life0", default=None, help="то же с BBA до подъёма (--diag --bba-at 0; по умолч. "
                                                        "co_existence_exp{N}_life_diag_bba0.csv)")
    ap.add_argument("--diag-beam", default=None, help="то же с наладкой живым пучком (--boot beam,…; по умолч. "
                                                       "co_existence_exp{N}_life_diag_beam.csv)")
    ap.add_argument("--first-turn", default=None, help="CSV опыта first_turn.py (через запятую «подпись=путь»; по умолч. "
                                                        "first_turn_exp{N}_pysc.csv и _apsu.csv)")
    ap.add_argument("--turns", type=int, default=512)
    ap.add_argument("--da-seeds", type=int, default=30)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    import json
    rp = a.raw or os.path.join(RES, f"co_existence_exp{a.lattice}.csv")
    import glob
    if a.boot:
        bps = [p for p in a.boot.split(",") if p.strip()]
    else:
        bps = sorted(glob.glob(os.path.join(RES, f"co_existence_exp{a.lattice}_boot*.csv")))
    raw, boot = load(rp), [r for p in bps for r in load(p)]
    lp = a.loco or os.path.join(RES, f"co_existence_exp{a.lattice}_loco.csv")
    lc = load(lp)
    lfp = a.life or os.path.join(RES, f"co_existence_exp{a.lattice}_life.csv")
    lf = load(lfp)
    lfm = os.path.splitext(lfp)[0] + "_meta.json"
    variants = [("BBA после подъёма", load(a.diag_life or os.path.join(RES, f"co_existence_exp{a.lattice}_life_diag.csv"))),
                ("BBA до подъёма", load(a.diag_life0 or os.path.join(RES, f"co_existence_exp{a.lattice}_life_diag_bba0.csv"))),
                ("живой пучок", load(a.diag_beam or os.path.join(RES, f"co_existence_exp{a.lattice}_life_diag_beam.csv")))]
    if a.first_turn:
        fts = [tuple(t.split("=", 1)) for t in a.first_turn.split(",") if "=" in t]
    else:
        fts = [("pySC: подъём до ВЧ", os.path.join(RES, f"first_turn_exp{a.lattice}_pysc.csv")),
               ("APS-U: ВЧ до подъёма", os.path.join(RES, f"first_turn_exp{a.lattice}_apsu.csv"))]
    ft_sets = [(lab, load(p), "") for lab, p in fts] + [("цепочка APS-U, --boot beam", variants[-1][1], "ft_")]

    def meta_of(p):
        m = os.path.splitext(p)[0] + "_meta.json"
        return json.load(open(m, encoding="utf-8")) if os.path.exists(m) else {}
    if not raw:
        raise SystemExit("нет данных сырого прогона (co_existence.py)")
    out = a.out or os.path.join(RES, "html", f"co_existence_exp{a.lattice}.html")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with open(out, "w", encoding="utf-8") as f:
        meta = dict(lattice=a.lattice, turns=a.turns, da_seeds=a.da_seeds)
        meta.update(meta_of(rp)); meta["boot_meta"] = next((m for m in map(meta_of, bps) if m), {})
        ideal = os.path.join(RES, f"co_existence_exp{a.lattice}_ideal.json")
        if os.path.exists(ideal):
            meta["ideal_da"] = json.load(open(ideal, encoding="utf-8")).get("da")
        if os.path.exists(lfm):
            meta["life_meta"] = json.load(open(lfm, encoding="utf-8"))
            meta["life_meta"]["touschek_note"] = meta["life_meta"].get("touschek")
        il = os.path.join(RES, f"co_existence_exp{a.lattice}_ideal_life.json")
        if os.path.exists(il):
            meta["ideal_life_h"] = json.load(open(il, encoding="utf-8")).get("life_h")
        f.write(build(raw, boot, meta, lc, lf, variants, ft_sets))
    print("→", out)


if __name__ == "__main__":
    main()
