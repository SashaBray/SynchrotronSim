# -*- coding: utf-8 -*-
"""Время жизни пучка (synchrotronsim.lifetime): сверки формул и трекинга ядра, сводка вкладов для СИЛА-26.

    py -3.14 lifetime_check.py --lattice 26                 # таблица вкладов СИЛА-26 (газ, Тушек, квантовое) + скан
    py -3.14 lifetime_check.py --lattice 26 --gas N2:1 --pressure 2 --current 0.3 --track-acceptance
    py -3.14 lifetime_check.py validate --parts formulas,threshold,sila26   # сверки частями (≤ 1 мин каждая):
    py -3.14 lifetime_check.py validate --parts mc | quantum_x | quantum_s  # МК упругого, квантовое x и s
    … --save                                                # → workspace/results/lifetime/*.json (только с флагом)

ДОПУЩЕНИЯ СИЛА-26 (параметры командной строки): давление 1 нТорр, газ H2 80 % + CO 20 % (по числу молекул),
T = 293 К; камеры — apertures.csv БД (круглая Ø22 мм, ИД ±9×±2,4 мм — сами допущения до КД); ток 200 мА в
h = 1296 сгустках равномерно; ВЧ 8 МВ; связь κ = εy/εx = 0,1; эмиттанс и длина сгустка — нулевого тока (ri) или с IBS
из кэша bunch_ibs (--ibs, workspace/results/bunch/sila26.json); импульсный аксептанс — ЛИМА трекингом из кэша
bunch_ibs (lma_single.json; нет — высота ВЧ-ямы). Тушек — touschek.py по той же ЛИМА.
"""
import argparse
import json
import math
import os
import sys
import time

os.environ.setdefault("SS_SECTOR", "1")
import numpy as np

import ring_analysis as ra
import ring_cpp as rc
import ring_matrix as rm
from synchrotronsim import lattice as lt
from synchrotronsim import lifetime as lf

OUT = os.path.join("workspace", "results", "lifetime")
BUNCH = os.path.join("workspace", "results", "bunch")
S26_RF = dict(volt_mv=8.0, harmonic=1296, phase_deg=165.0)
C = lf.C_LIGHT


def save(name, d, enabled):
    if not enabled:
        return
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, f"{name}.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(d, f, ensure_ascii=False, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
    print(f"  → {p}")


# ---------------------------------------------------------------- игрушечное кольцо
def toy_lattice(E=3000.0, split=False, rf_mv=None, collimator=("rect", 3e-3, 1.5e-3), chamber=(0.02, 0.01),
                kf=2.7, kd=-2.4):
    """Кольцо FODO 8 ячеек (16 изгибов по 1 м, νx ≈ 2,16, νy ≈ 1,21) с коллиматором в 4-й ячейке. split — изгибы по
    8 кусков и квадруполи по 2 (узлы через ≤ 0,125 м внутри тел — для МК по s); rf_mv — резонатор (h = 20)."""
    ang = 2 * math.pi / 16
    lat = lt.Lattice("toy_life", energy_mev=E, rf=(rf_mv, 20) if rf_mv else None)
    for i in range(8):
        B = [lt.Bend("B", 0.125, ang / 8) for _ in range(8)] if split else [lt.Bend("B", 1.0, ang)]
        QF = [lt.Quad("QF", 0.1, kf), lt.Quad("QF", 0.1, kf)] if split else [lt.Quad("QF", 0.2, kf)]
        QD = [lt.Quad("QD", 0.1, kd), lt.Quad("QD", 0.1, kd)] if split else [lt.Quad("QD", 0.2, kd)]
        c = [lt.Drift(0.5)] + QF + [lt.Drift(0.3)] + B + [lt.Drift(0.3)] + QD + [lt.Drift(0.3)] + B + [lt.Drift(0.5)]
        if i == 0 and rf_mv:
            c = [lt.Drift(0.25), lt.Cavity("RF", volt_mv=rf_mv), lt.Drift(0.25)] + c[1:]
        if i == 3 and collimator:
            c = c[:-1] + [lt.Drift(0.2), lt.Collimator("COL", 0.1, *collimator), lt.Drift(0.2)]
        lat.extend(c)
    if chamber:
        lat.set_aperture("*", "ellipse", *chamber)
    return lat


_LID = [1970]


def toy_ring(**kw):
    ring_kw = dict(kw.pop("ring", {}))
    lat = toy_lattice(**kw)
    _LID[0] += 1
    return rc.CppRing(machine=lat.machine(_LID[0]), design_mev=lat.energy_mev, nsl=ring_kw.pop("nsl", 4),
                      radiation=ring_kw.pop("radiation", "off"), **ring_kw)


# ---------------------------------------------------------------- 1. формулы
def rutherford_2d(a2, tx, ty, m, shape, up=None):
    """Независимый расчёт сечения потерь: двойной интеграл dσ/dΩ = a²/(θ²+m)² по области потерь в (θ, φ)
    адаптивной квадратурой scipy (изломы — численно найденные). Для сверки с замкнутой формой."""
    from scipy import integrate
    from scipy.optimize import brentq
    X, Y = tx * tx, ty * ty
    rup = math.inf if up is None else float(up)

    def rcf(ph):
        c, s = abs(math.cos(ph)), abs(math.sin(ph))
        if shape == "ellipse":
            return 1.0 / math.sqrt(c * c / X + s * s / Y)
        return min(tx / c if c > 0 else math.inf, ty / s if s > 0 else math.inf)

    def g(ph):
        rc_ = rcf(ph)
        if rc_ >= rup:
            return 0.0
        tlo = rc_ / rup if math.isfinite(rup) else 0.0
        v, _ = integrate.quad(lambda t: a2 / ((rc_ / t) ** 2 + m) ** 2 * (rc_ / t) * rc_ / t ** 2 if t > 0 else 0.0,
                              tlo, 1.0, limit=200, epsabs=0, epsrel=1e-11)
        return v
    pts = [math.atan2(ty, tx)]
    if math.isfinite(rup):
        ph = np.linspace(0, math.pi / 2, 201)
        d = np.array([rcf(p) for p in ph]) - rup
        for i in np.nonzero(np.sign(d[:-1]) != np.sign(d[1:]))[0]:
            pts.append(brentq(lambda p: rcf(p) - rup, ph[i], ph[i + 1], xtol=1e-15))
    v, _ = integrate.quad(g, 0, math.pi / 2, limit=400, epsabs=0, epsrel=1e-11, points=sorted(pts))
    return 4.0 * v


def check_formulas():
    out = {}
    print("— радиационная длина газа против PDG:")
    x0 = {}
    for k, v in lf.X0_PDG_G_CM2.items():
        x = lf.radiation_length({k: 1}) * 0.1
        x0[k] = (x, v)
        print(f"   {k:4s} {x:8.3f} г/см² (PDG {v:6.2f}, {(x / v - 1) * 100:+.3f} %)")
    out["X0"] = x0
    print("— сечение потерь (Резерфорд с экранированием): замкнутая форма / квадратура модуля против 2D-интеграла:")
    rows = []
    a2 = float(lf.rutherford_a2(7, 6000.0))
    for tx, ty, mu, shape, up in [(1e-4, 3e-4, float(lf.screening_angle(7, 6000.0)), "ellipse", None),
                                  (1e-4, 3e-4, 5e-5, "ellipse", None), (1e-4, 3e-4, 5e-5, "rect", None),
                                  (2e-4, 2e-4, 0.0, "rect", None), (1e-4, 3e-4, 0.0, "ellipse", 2e-4),
                                  (1e-4, 3e-4, 3e-5, "rect", 2e-4)]:
        m = mu * mu
        if up is None and shape == "ellipse":
            mod = math.pi * a2 / m * (1 - 1 / math.sqrt((1 + m / tx ** 2) * (1 + m / ty ** 2))) if m else \
                math.pi * a2 / 2 * (1 / tx ** 2 + 1 / ty ** 2)
        else:
            mod = 0.5 * a2 * float(lf._phi_integral(np.array([tx * tx]), np.array([ty * ty]), np.array([m]),
                                                     np.array([np.inf if up is None else up * up]), shape)[0])
        ref = rutherford_2d(a2, tx, ty, m, shape, up)
        rows.append(dict(shape=shape, tx=tx, ty=ty, theta_mu=mu, up=up, formula=mod, numeric=ref, rel=mod / ref - 1))
        print(f"   {shape:7s} θx {tx:.0e} θy {ty:.0e} θμ {mu:.1e} θup {up}: {mod:.6e} против {ref:.6e} ({mod / ref - 1:+.1e})")
    out["cross_section"] = rows
    # предельные случаи
    s_scr = float(lf.elastic_cross_section(7, 1e-4, 3e-4, 6000.0, screening=True))
    s_no = float(lf.elastic_cross_section(7, 1e-4, 3e-4, 6000.0, screening=False))
    leduff = 2 * math.pi * 49 * lf.R_E_M ** 2 / lf.kin(6000.0)["gamma"] ** 2 * (1 / 1e-8 + 1 / 9e-8)
    print(f"— предел: экранирование при 6 ГэВ меняет σ на {s_scr / s_no - 1:+.1e}; без него ≡ Le Duff 2πZ²r_e²/γ²·(1/θx²+1/θy²):"
          f" {s_no / leduff - 1:+.1e}")
    out["limits"] = dict(screening_6gev=s_scr / s_no - 1, leduff=s_no / leduff - 1)
    print("— тормозное: Tsai (PDG) против упрощённой формы Le Duff/Wiedemann (δ = 3 %):")
    br = {}
    for Z in (1, 6, 7, 8, 18):
        a = float(lf.brems_cross_section(Z, 0.03)); b = float(lf.brems_cross_section_approx(Z, 0.03))
        br[Z] = b / a - 1
        print(f"   Z = {Z:2d}: {a:.4e} м², упрощённая {b / a - 1:+.2%}")
    out["brems_approx"] = br
    se = float(lf.electron_inelastic_cross_section(0.03, 6000.0))
    ref = 2 * math.pi * lf.R_E_M ** 2 / (lf.kin(6000.0)["gamma"] * 0.03)
    print(f"— неупругое на e (Мёллер, δ = 3 %, 6 ГэВ): {se:.4e} м², ведущий член 2πr_e²/(γδ) {ref:.4e} ({se / ref - 1:+.2%},"
          f" поправка −1/T_max)")
    out["moller"] = dict(sigma=se, leading=ref)
    return out


# ---------------------------------------------------------------- 2. порог удара против √(A/β)
def check_threshold_toy(turns=300):
    r = toy_ring()
    try:
        G = lf.ring_grid(r)
        acc = lf.acceptance(G)
        tw = G["tw"]
        rows = np.array([0, 3, 5, 9, 15, 20, 27, 31])
        res = {}
        for pl in ("x", "y"):
            th = lf.kick_threshold(r, rows, pl, turns=turns, theta_grid=np.geomspace(1e-5, 1e-2, 80), fine=30)
            pred = np.sqrt(acc["A" + pl] / tw["beta" + pl][rows])
            res[pl] = dict(rows=rows.tolist(), track=th.tolist(), formula=pred.tolist(), rel=(th / pred - 1).tolist())
            print(f"   {pl}: θ_max трекинг/√(A/β) − 1 = " + ", ".join(f"{v:+.2%}" for v in th / pred - 1)
                  + f"  (A_{pl} = {acc['A' + pl]:.3e} м·рад)")
        res["acceptance"] = {k: v for k, v in acc.items()}
        return res
    finally:
        r.close()


def check_threshold_sila26(n_rows=8, turns=100):
    r = rc.CppRing(lattice=26, design_mev=6000.0, radiation="off")
    try:
        G = lf.ring_grid(r)
        acc = lf.acceptance(G)
        tw = G["tw"]
        devs = [str(m.dev) for m in r.mags]
        per = r.n_mag // 40
        rows = np.unique(np.r_[np.linspace(0, per - 1, n_rows).astype(int), acc["where_x"]["elem"],
                               acc["where_y"]["elem"]])
        res = dict(rows=rows.tolist(), dev=[devs[k] for k in rows], acceptance=acc)
        for pl in ("x", "y"):
            th = lf.kick_threshold(r, rows, pl, turns=turns, theta_grid=np.geomspace(2e-5, 3e-3, 40), fine=12)
            pred = np.sqrt(acc["A" + pl] / tw["beta" + pl][rows])
            Aeff = tw["beta" + pl][rows] * th ** 2
            res[pl] = dict(track=th.tolist(), formula=pred.tolist(), A_track=Aeff.tolist(), A_track_min=float(Aeff.min()))
            print(f"   {pl}: θ_max трекинг/√(A/β): " + ", ".join(f"{a / b:.3f}" for a, b in zip(th, pred))
                  + f"; A_эфф = min β·θ_max² = {Aeff.min():.3e} против A = {acc['A' + pl]:.3e} м·рад")
        return res
    finally:
        r.close()


# ---------------------------------------------------------------- 3. МК упругого рассеяния
def elastic_mc(n_kicks=10000, turns=100, seed=1, E=3000.0, gas=None):
    """Монте-Карло: место s — равномерно по кольцу, угол — по Резерфорду (без экранирования) выше θ_lo(s) =
    0,8·min(√(A_x/β_x(s)), √(A_y/β_y(s))) (выборка по значимости: ниже потерь нет — сверено порогом), трекинг ядра
    turns оборотов с камерами. 1/τ_МК = v·n·⟨σ(θ > θ_lo(s))·[потеряна]⟩ против формулы (gas_rates, без
    экранирования и электронов). Изгибы порезаны (тела ≤ 0,125 м): удар внутри тела переносится на его выход."""
    r = toy_ring(E=E, split=True)
    try:
        G = lf.ring_grid(r)
        acc = lf.acceptance(G)
        g = gas or lf.gas({"N2": 1.0}, 1e-6, unit="Pa")
        form = {sh: lf.gas_rates(G, g, E, acc=acc, shape=sh, screening=False, electrons=False)["rates"]["elastic"]
                for sh in ("auto", "ellipse", "rect")}
        tw = G["tw"]
        n = r.n_mag
        s_out = np.asarray(r.s_out); s_in = np.asarray(r.s_in); Cr = r.circumference
        rng = np.random.default_rng(seed)
        s = rng.random(n_kicks) * Cr
        k = np.searchsorted(s_out, s, side="right") - 1
        l = s - np.where(k >= 0, s_out[np.maximum(k, 0)], 0.0)
        in_body = (k + 1 < n) & (s > s_in[np.minimum(k + 1, n - 1)])
        k = np.where(in_body, k + 1, k)
        l = np.where(in_body, 0.0, l)
        row = np.where(k >= 0, k, n)
        T = {q: np.asarray(tw[q], float)[row] for q in ("betax", "alphax", "betay", "alphay", "etax", "etaxp", "etay",
                                                         "etayp")}
        T.update(x=np.zeros(n_kicks), xp=np.zeros(n_kicks), y=np.zeros(n_kicks), yp=np.zeros(n_kicks))
        D = lf._drift(T, l)
        th_lo = 0.8 * np.minimum(np.sqrt(acc["Ax"] / D["betax"]), np.sqrt(acc["Ay"] / D["betay"]))
        u = 1.0 - rng.random(n_kicks)
        th = th_lo / np.sqrt(u)
        ph = 2 * math.pi * rng.random(n_kicks)
        tx, ty = th * np.cos(ph), th * np.sin(ph)
        lost = np.zeros(n_kicks, bool)
        co = np.zeros(6); co[:4] = np.asarray(ra.closed_orbit(r), float)[:4]
        el = np.vstack([r.track_elements([co])[0][:n], co])                  # орбита на выходах и у плоскости
        t0 = time.time()
        for kk in np.unique(row):
            sel = np.nonzero(row == kk)[0]
            st = np.tile(el[kk], (sel.size, 1))
            st[:, 1] += tx[sel]; st[:, 3] += ty[sel]
            st[:, 0] -= tx[sel] * l[sel]; st[:, 2] -= ty[sel] * l[sel]        # удар в s ⇔ дрейф назад до выхода
            tr = r.track_tbt(st, turns) if kk == n else r.track_tbt_from(st, int(kk), turns)
            lost[sel] = ~np.all(np.isfinite(tr[:, -1, :]), axis=1)
        a2 = float(lf.rutherford_a2(7, E))
        sig_lo = math.pi * a2 / th_lo ** 2
        nat = 2 * float(g.molecule_density(0.0))
        v = lf.kin(E)["beta"] * C
        terms = v * nat * sig_lo * lost
        rate = float(terms.mean()); err = float(terms.std(ddof=1) / math.sqrt(n_kicks))
        print(f"   МК: 1/τ = {rate:.4e} ± {err:.1e} 1/с (потеряно {lost.mean():.1%}, {time.time() - t0:.0f} с);"
              f" формула {form['auto']:.4e} (граница {lf.auto_shape(G, acc)}; эллипс {form['ellipse']:.4e},"
              f" прямоуг. {form['rect']:.4e}) → {(rate - form['auto']) / err:+.1f}σ")
        return dict(rate_mc=rate, err=err, formula=form, lost=float(lost.mean()), shape=lf.auto_shape(G, acc),
                    n_kicks=n_kicks, turns=turns)
    finally:
        r.close()


# ---------------------------------------------------------------- 4. квантовое время жизни
def _equilibrium_states(tw, ri, n, rng, co):
    """Гауссов пучок с равновесными εx, σδ, σz (ri) в плоскости старта; затем релаксация на ядре."""
    bx, ax, D, Dp = (float(tw[k][-1]) for k in ("betax", "alphax", "etax", "etaxp"))
    ex, sd, sz = ri["ex0"], ri["Sdelta0"], ri["Sz0"]
    u, w = rng.standard_normal(n), rng.standard_normal(n)
    d = sd * rng.standard_normal(n)
    st = np.tile(np.asarray(co, float), (n, 1))
    st[:, 0] += math.sqrt(ex * bx) * u + D * d
    st[:, 1] += math.sqrt(ex / bx) * (w - ax * u) + Dp * d
    st[:, 4] += sz * rng.standard_normal(n)
    st[:, 5] += d
    return st


def _loss_rate(res, t1, t2):
    """Скорость потерь (1/оборот) в окне оборотов [t1, t2): потери / частице-обороты живых."""
    turn = np.where(res["alive"], 10 ** 9, res["turn"])
    lost = int(np.sum((turn >= t1) & (turn < t2)))
    expo = float(np.sum(np.clip(np.minimum(turn, t2) - t1, 0, None)))
    return lost / expo if expo > 0 else float("nan"), lost


def quantum_check(plane="x", xi_targets=(2.5,), n=800, relax=1500, run=2500, E=6000.0, seed=3):
    """Квантовое время жизни против трекинга ядра radiation=quantum (игрушечное кольцо при E: τx ≈ 600 об.).
    plane="x": камера — только коллиматор, полуширина a под ξ = a²/(2σx²) (σx — измерен трекингом в его месте);
    plane="s": ВЧ снижено до δ_rf ≈ √(2ξ)·σδ, камера Ø 100 мм всюду (ушедшие из ямы теряют энергию и попадают в
    стенку дисперсией). τ — время затухания ядра (собственные числа матрицы оборота), Сэндс: (τ/2)e^ξ/ξ."""
    import touschek as tk
    rng = np.random.default_rng(seed)
    out = []
    rm_ = toy_ring(E=E, rf_mv=70.0, collimator=("rect", 0.05, 0.05), chamber=None,
                   ring=dict(rf=dict(volt_mv=70.0, harmonic=20, phase_deg=150.0), radiation="mean", apertures=None))
    ri = rm.radiation_integrals(rm_)
    U0 = ri["U0"]
    T0 = rm_.circumference / C
    jcol = [i for i, m in enumerate(rm_.mags) if str(m.dev) == "COL"][0]
    rm_.close()
    for xi_t in xi_targets:
        if plane == "x":
            V = 70.0
        else:                                            # δ_rf(V) = √(2ξ)·σδ — подбор напряжения
            from scipy.optimize import brentq
            want = math.sqrt(2 * xi_t) * ri["Sdelta0"]
            V = brentq(lambda v: tk.rf_acceptance(v, U0, ri["alphac"], 20, E) - want, U0 * 1.0001, U0 * 3)
        ph = 180.0 - math.degrees(math.asin(U0 / V))
        rf = dict(volt_mv=V, harmonic=20, phase_deg=ph)
        rmean = toy_ring(E=E, rf_mv=V, collimator=("rect", 0.05, 0.05), chamber=None,
                         ring=dict(rf=rf, radiation="mean", apertures=None))
        co = np.asarray(ra.closed_orbit(rmean, dims=6), float)
        dmp = ra.damping_from_matrix(ra.one_turn_matrix(rmean, orbit=co)[1], rmean.circumference)
        tw_m = ra.twiss(rmean)
        ri_v = rm.radiation_integrals(rmean)
        rmean.close()
        rq = toy_ring(E=E, rf_mv=V, collimator=("rect", 0.05, 0.05), chamber=None,
                      ring=dict(rf=rf, radiation="quantum", apertures=None, seed=int(seed * 1000 + xi_t * 10)))
        try:
            st = _equilibrium_states(tw_m, ri_v, n, rng, co)
            t0 = time.time()
            if plane == "s":                               # камера с самого начала: ушедшие из ямы — NaN
                rq.set_apertures(np.tile([1, 0.05, 0.05, 0.0, 0.0], (rq.n_mag, 1)))
            st = rq.track(st, relax)
            st = st[np.all(np.isfinite(st), axis=1)]
            bpm = rq.track_bpm(st, 60, [jcol])[:, :, 0, :]                     # (n, 60, 6) у коллиматора
            x0 = float(np.nanmean(bpm[:, :, 0]))
            sx = float(np.nanstd(bpm[:, :, 0]))
            sd = float(np.nanstd(bpm[:, :, 5]))
            ap = np.zeros((rq.n_mag, 5))
            if plane == "x":
                a = sx * math.sqrt(2 * xi_t)
                ap[jcol] = (2, a, 1.0, x0, 0.0)                                  # центр — на средней орбите
                xi = a * a / (2 * sx * sx)
                tau = dmp["x"]["tau_turns"]
            else:
                ap[:] = (1, 0.05, 0.05, 0.0, 0.0)
                d_rf = tk.rf_acceptance(V, ri_v["U0"], ri_v["alphac"], 20, E)
                xi = d_rf ** 2 / (2 * sd * sd)
                tau = dmp["s"]["tau_turns"]
            rq.set_apertures(ap)
            res = rq.track_loss(st, run)
            rate, nl = _loss_rate(res, int(min(0.3 * run, 2 * tau)), run)      # после переходного (~2τ затухания)
            tau_meas = 1.0 / rate if rate > 0 else math.inf
            tau_f = lf.quantum_lifetime(tau, xi)
            rel = math.sqrt(max(nl, 1))
            out.append(dict(plane=plane, xi=xi, V=V, tau_damp_turns=tau, sigma=(sx if plane == "x" else sd),
                            tau_track_turns=tau_meas, tau_err=tau_meas / rel, tau_sands_turns=tau_f, lost=nl,
                            seconds=time.time() - t0))
            print(f"   {plane}: ξ = {xi:.2f} (σ трекинга), τ_затух {tau:.0f} об.: τ_q трекинг {tau_meas:.0f} ± "
                  f"{tau_meas / rel:.0f} об. ({nl} потерь), Сэндс {tau_f:.0f} об. (×{tau_meas / tau_f:.2f}), "
                  f"{time.time() - t0:.0f} с")
        finally:
            rq.close()
    return out


def validate(quick=False, save_=False, parts=None):
    """Сверки по частям (parts: formulas, threshold, sila26, mc, quantum_x, quantum_s; None — все; полный прогон
    ~3 мин — запускайте частями: каждая ≤ ~60 с)."""
    parts = set(parts or ("formulas", "threshold", "sila26", "mc", "quantum_x", "quantum_s"))
    out = {}
    t0 = time.time()
    if "formulas" in parts:
        print("=== 1. формулы")
        out["formulas"] = check_formulas()
    if "threshold" in parts:
        print("=== 2. порог угла удара (трекинг ядра) против √(A/β(s)): игрушечное кольцо с коллиматором")
        out["threshold_toy"] = check_threshold_toy()
    if "sila26" in parts:
        print("=== 2б. то же на СИЛА-26 (камеры БД; секступоли — динамика)")
        out["threshold_sila26"] = check_threshold_sila26()
    if "mc" in parts:
        print("=== 3. МК упругого рассеяния (розыгрыш Резерфорда, трекинг ядра с камерами)")
        out["mc"] = elastic_mc(n_kicks=4000 if quick else 12000)
    if "quantum_x" in parts:
        print("=== 4. квантовое время жизни (x) против трекинга radiation=quantum")
        out["quantum_x"] = quantum_check("x", (2.0,) if quick else (2.0, 3.0), n=500 if quick else 800,
                                         run=1500 if quick else 3000)
    if "quantum_s" in parts:
        print("=== 5. квантовое продольное (мелкая ВЧ-яма) против трекинга")
        out["quantum_s"] = quantum_check("s", (2.0, 3.0, 4.0), n=2000, relax=500, run=2500)
    print(f"    {time.time() - t0:.0f} с")
    save("validate_" + "_".join(sorted(parts)), out, save_)
    return out


# ---------------------------------------------------------------- СИЛА-26
def _tile(s, sc, y, period):
    s0 = sc[0]
    ph = (np.asarray(sc) - s0) % period
    o = np.argsort(ph); ph, y = ph[o], np.asarray(y)[o]
    x = (np.asarray(s) - s0) % period
    return np.interp(x, np.r_[ph - period, ph, ph + period], np.r_[y, y, y])


def sila26(gas_spec="H2:0.8,CO:0.2", pressure_ntorr=1.0, temperature=293.15, current=0.2, coupling=0.1, use_ibs=False,
           track_acceptance=False, save_=False):
    t0 = time.time()
    r = rc.CppRing(lattice=26, design_mev=6000.0, radiation="off", rf=S26_RF)
    try:
        ri = rm.radiation_integrals(r)
        G = lf.ring_grid(r)
        Cr = G["C"]
        h = S26_RF["harmonic"]
        Ib = current / h
        # импульсный аксептанс: ЛИМА трекингом (кэш bunch_ibs) — иначе высота ВЧ-ямы
        import touschek as tk
        d_rf = tk.rf_acceptance(S26_RF["volt_mv"], ri["U0"], ri["alphac"], h, 6000.0)
        lma_p = os.path.join(BUNCH, "lma_single.json")
        if os.path.exists(lma_p):
            with open(lma_p, encoding="utf-8") as f:
                L = json.load(f)
            per = L["C"] / L["cells"]

            def dacc(s):
                return (np.minimum(_tile(s, L["s"], L["dpos"], per), d_rf),
                        np.minimum(np.abs(_tile(s, L["s"], L["dneg"], per)), d_rf))
            lma_src = f"ЛИМА трекингом (кэш {lma_p}: {L['turns']} об., δ− {max(L['dneg']) * 100:.1f}…{min(L['dneg']) * 100:.1f} %)"
        else:
            dacc = d_rf
            lma_src = f"нет кэша ЛИМА — высота ВЧ-ямы δ_rf = {d_rf * 100:.2f} % (оценка сверху)"
        ex = ri["ex0"] / (1 + coupling); ey = coupling * ex; sd = ri["Sdelta0"]; sz = ri["Sz0"]
        beam_src = f"нулевой ток: εx = εx0/(1+κ), κ = {coupling}"
        if use_ibs:
            p = os.path.join(BUNCH, "sila26.json")
            with open(p, encoding="utf-8") as f:
                d = json.load(f)["design"]["single"]
            ex, ey, sd, sz = d["ex"], d["ey"], d["sp"], d["ss"]
            beam_src = f"с IBS при {current * 1e3:.0f} мА (кэш {p}, κ = 0,1)"
        dyn = None
        if track_acceptance:
            th = check_threshold_sila26(n_rows=8, turns=100)
            dyn = (th["x"]["A_track_min"], th["y"]["A_track_min"])
        g = lf.gas(gas_spec, pressure_ntorr, unit="nTorr", temperature_k=temperature)
        b = lf.budget(r, g, grid=G, ri=ri, ex=ex, ey=ey, sigma_delta=sd, sigma_z=sz, bunch_current_a=Ib,
                      delta_acc=dacc, delta_rf=d_rf, dynamic=dyn, touschek_step=4)
        acc = b["parts"]["acceptance"]
        devs = [str(m.dev) for m in r.mags]
        print(f"СИЛА-26, 6 ГэВ, e⁻: C = {Cr:.2f} м; газ {g.describe()} (ДОПУЩЕНИЕ)")
        print(f"  аксептанс A_x = {acc['Ax'] * 1e6:.3f} мкм ({devs[acc['where_x']['elem']]}, a = {acc['where_x']['a'] * 1e3:.2f} мм,"
              f" β = {acc['where_x']['beta']:.2f} м), A_y = {acc['Ay'] * 1e6:.3f} мкм ({devs[acc['where_y']['elem']]},"
              f" a = {acc['where_y']['a'] * 1e3:.2f} мм, β = {acc['where_y']['beta']:.2f} м)"
              + (f"; динамический (трекинг): {dyn[0] * 1e6:.3f}/{dyn[1] * 1e6:.3f} мкм" if dyn else ""))
        print(f"  граница потерь: {b['parts']['shape']}; импульсный аксептанс: {lma_src}")
        print(f"  пучок: {beam_src}; εx {ex * 1e12:.2f} пм, εy {ey * 1e12:.2f} пм, σδ {sd:.3e}, σz {sz * 1e3:.2f} мм;"
              f" ток {current * 1e3:.0f} мА / {h} = {Ib * 1e3:.4f} мА на сгусток (N = {b['parts']['N']:.3e})")
        print(f"  ξ квант.: x {b['parts']['quantum']['xi_x']:.3g}, y {b['parts']['quantum']['xi_y']:.3g},"
              f" s {b['parts']['quantum']['xi_s']:.3g} (δ_rf = {d_rf * 100:.2f} %)")
        print(lf.table(b))
        by = b["parts"]["gas"]["by_atom"]
        print("  по атомам газа, 1/ч: " + "; ".join(
            f"{c}: " + ", ".join(f"Z={Z} {v * 3600:.3g}" for Z, v in by[c].items()) for c in ("elastic", "elastic_e", "brems")))
        sc = lf.scan(b, pressure_factors=(0.3, 1.0, 3.0, 10.0),
                     bunch_currents_a=[I / h for I in (0.05, 0.1, 0.2, 0.3, 0.5)])
        print("  скан: P (нТорр) × ток (мА) → τ полное, ч  [газ ∝ P; Тушек ∝ ток сгустка, размеры сгустка прежние]")
        Ps = sorted({row["P_factor"] for row in sc})
        Is = sorted({row["I_b"] for row in sc})
        print("   P\\I " + "".join(f"{I * h * 1e3:9.0f}" for I in Is))
        for f in Ps:
            print(f"  {pressure_ntorr * f:5.2g} " + "".join(
                f"{next(x['tau_s'] for x in sc if x['P_factor'] == f and x['I_b'] == I) / 3600:9.2f}" for I in Is))
        print(f"  ({time.time() - t0:.0f} с)")
        res = dict(budget=dict(rates=b["rates"], tau_s=b["tau_s"], parts={k: v for k, v in b["parts"].items()
                                                                          if k not in ("gas",)}),
                   by_atom=by, scan=sc, lma=lma_src, beam=beam_src, gas=g.describe())
        save("sila26", res, save_)
        return res
    finally:
        r.close()


def main():
    sys.stdout.reconfigure(encoding="utf-8", line_buffering=True)
    ap = argparse.ArgumentParser(description="Время жизни пучка: газ, квантовое, Тушек")
    ap.add_argument("exp", nargs="?", default="sila26", help="sila26 | validate")
    ap.add_argument("--lattice", type=int, default=26)
    ap.add_argument("--gas", default="H2:0.8,CO:0.2", help="состав газа по числу молекул (ДОПУЩЕНИЕ)")
    ap.add_argument("--pressure", type=float, default=1.0, help="давление, нТорр (ДОПУЩЕНИЕ)")
    ap.add_argument("--temperature", type=float, default=293.15)
    ap.add_argument("--current", type=float, default=0.2, help="полный ток, А (равномерно по h сгусткам)")
    ap.add_argument("--coupling", type=float, default=0.1)
    ap.add_argument("--ibs", action="store_true", help="эмиттанс/σz с IBS из кэша bunch_ibs")
    ap.add_argument("--track-acceptance", action="store_true", help="динамический аксептанс порогом удара (трекинг)")
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--parts", default=None, help="validate: formulas,threshold,sila26,mc,quantum_x,quantum_s")
    ap.add_argument("--save", action="store_true", help="записать json в workspace/results/lifetime")
    a = ap.parse_args()
    if a.exp == "validate":
        validate(a.quick, a.save, a.parts.split(",") if a.parts else None)
    else:
        if a.lattice != 26:
            raise SystemExit("пока только --lattice 26 (СИЛА-26); прочие решётки — через synchrotronsim.lifetime.budget")
        sila26(a.gas, a.pressure, a.temperature, a.current, a.coupling, a.ibs, a.track_acceptance, a.save)


if __name__ == "__main__":
    main()
