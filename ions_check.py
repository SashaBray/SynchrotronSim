# -*- coding: utf-8 -*-
"""Опыт инструмента 15: ионы остаточного газа, быстрая ионная неустойчивость (synchrotronsim.ions).

    py -3.14 ions_check.py validate   # таблица поля ≡ Бассетти–Эрскин; C++ ≡ эталон; баланс импульсов; частота
                                      # пробного иона ≡ линейная формула; порог критической массы; рост ∝ давлению
    py -3.14 ions_check.py sila       # СИЛА-26: рост FBII по газу, заполнению (щели) и току; посгустковая ОС
Итоги — workspace/results/ions/*.json; отчёт — collective_report.py (раздел ионов).

ДОПУЩЕНИЯ (ориентиры — research_notes/Ориентиры для пункта 15/ions_feedback_autodiff.md): давление 1 нТорр при 300 К
(расчётная база 4GLS, «100 А·ч»; кондиционированное NEG-кольцо — 0,1–0,3 нТорр), составы: чистый CO
(пессимистично), «APS-U» (H₂ 43 %, CH₄ 8 %, CO 36 %, CO₂ 13 %), «MAX IV» (H₂ 96 % …); εy = 0,1·εx; точки
взаимодействия — N равноотстоящих по кольцу с β, α, η, фазами из Твисса реш. 26; макроионов на пролёт — 5 на сорт.
"""
import json
import math
import os
import sys
import time

os.environ.setdefault("SS_SECTOR", "1")
for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np

import collective_check as cc
from synchrotronsim import collective as co
from synchrotronsim import ions as io

OUT = os.path.join("workspace", "results", "ions")
QE = 1.602176634e-19


def save(name, obj):
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, f"{name}.json")

    def conv(o):
        if isinstance(o, dict):
            return {str(k): conv(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [conv(v) for v in o]
        if isinstance(o, np.ndarray):
            return conv(o.tolist())
        if isinstance(o, (np.floating, float)):
            v = float(o)
            return v if math.isfinite(v) else None
        if isinstance(o, np.integer):
            return int(o)
        return o
    json.dump(conv(obj), open(p, "w", encoding="utf-8"), ensure_ascii=False)
    print(f"→ {p}", flush=True)


def points26(n_ip=5, refresh=False):
    """N точек взаимодействия по кольцу реш. 26 (равноотстоящие по s, ближайший выход элемента): β, α, η, ψ."""
    p = os.path.join(OUT, f"points26_{n_ip}.json")
    if os.path.exists(p) and not refresh:
        return json.load(open(p, encoding="utf-8"))
    import ring_analysis as ra
    import ring_cpp as rc
    r = rc.CppRing(lattice=26, design_mev=6000.0, nsl=5, radiation="off", apertures=None)
    tw = ra.twiss(r)
    s = np.asarray(tw["s"], float)
    pts = []
    for k in range(n_ip):
        target = s[0] + k * r.circumference / n_ip
        i = int(np.argmin(np.abs(s - target)))
        pts.append(dict(s=float(s[i] - s[0]), betax=float(tw["betax"][i]), betay=float(tw["betay"][i]),
                        alphax=float(tw["alphax"][i]), alphay=float(tw["alphay"][i]), etax=float(tw["etax"][i]),
                        psix=float(tw["psix"][i]), psiy=float(tw["psiy"][i])))
    r.close()
    os.makedirs(OUT, exist_ok=True)
    json.dump(pts, open(p, "w", encoding="utf-8"), indent=1)
    return pts


def fills(h, I0, T0):
    """Схемы заполнения при одном суммарном токе: без щелей; одна щель 10 %; 8 и 16 цугов со щелями по 2 корзины."""
    out = {"без щелей": co.uniform_fill(h, I0, T0)}
    f = np.zeros(h); n = int(round(0.9 * h)); f[:n] = I0 * T0 / n; out["щель 10 %"] = f
    for nt in (8, 16):
        f = np.zeros(h)
        L = h // nt
        for t in range(nt):
            f[t * L:t * L + L - 2] = 1.0
        f *= I0 * T0 / f.sum()
        out[f"{nt} цугов, щели по 2"] = f
    return out


# ============================================================================== сверки
def validate():
    t0 = time.time()
    lr, _ = cc.ring26()
    gamma = lr.E / io.ME_EV
    res = {}
    sx, sy = 12e-6, 4e-6
    # 1. таблица поля
    p = io.make_point(sx, sy, 1.0, gamma, [(28.0, 0.0)], backend="cpp")
    rng = np.random.default_rng(1)
    X = rng.uniform(-12, 12, 4000) * sx; Y = rng.uniform(-12, 12, 4000) * sy
    Fx, Fy = io.be_field(X, Y, sx, sy)
    T = np.array([p.field(x, y) for x, y in zip(X, Y)])
    Fm = np.hypot(Fx, Fy)
    res["table_rel_err"] = float(np.max(np.hypot(T[:, 0] - Fx, T[:, 1] - Fy) / Fm))
    Xf = np.array([10.2, 15, 30, 50]) * sx; Yf = np.array([0.5, 20, 40, 60]) * sy    # вне таблицы — мультипольный ряд
    fx, fy = io.be_field(Xf, Yf, sx, sy)
    T = np.array([p.field(x, y) for x, y in zip(Xf, Yf)])
    res["far_field_rel_err"] = float(np.max(np.hypot(T[:, 0] - fx, T[:, 1] - fy) / np.hypot(fx, fy)))
    print("таблица поля:", res["table_rel_err"], "дальнее поле:", res["far_field_rel_err"], flush=True)
    # 2. C++ ≡ эталон: 40 сгустков × 3 оборота
    rates = io.ion_rates(io.MIXES["APS-U"], 1.0, gamma)
    pc = io.make_point(sx, sy, 20.0, gamma, rates, n_macro=3, seed=5, backend="cpp")
    pp = io.make_point(sx, sy, 20.0, gamma, rates, n_macro=3, seed=5, backend="py")
    M = 40
    Ne = np.full(M, 4e9)
    dmax = 0.0
    xb = 1e-6 * rng.standard_normal(M); yb = 1e-6 * rng.standard_normal(M)
    for turn in range(3):
        t = turn * lr.T0 + np.arange(M) * lr.Trf * 2
        a = pc.pass_bunches(t, Ne, xb, yb)
        b = pp.pass_bunches(t, Ne, xb, yb)
        dmax = max(dmax, float(np.max(np.abs(np.asarray(a[0]) - b[0]) + np.abs(np.asarray(a[1]) - b[1]))))
    sc, sp_ = pc.state(), pp.state()
    res["cpp_vs_py"] = dict(kick_max_abs=dmax, kick_scale=float(np.max(np.abs(b[1]))), n_ions=[len(sc), len(sp_)],
                            state_max_abs=(float(np.max(np.abs(sc - sp_) / (np.max(np.abs(sp_), axis=0) + 1e-300)))
                                           if len(sc) == len(sp_) else None))     # по столбцам, к их масштабу
    print("C++ ≡ эталон:", res["cpp_vs_py"], flush=True)
    # 3. баланс импульсов за один пролёт (без рождения): Σ w·A·Δv = −N_e·γ·(m_e/m_p)·c·Δx'
    pc = io.make_point(sx, sy, 20.0, gamma, [(28.0, 0.0)], n_macro=1, seed=5, backend="cpp")
    pc.clear_x = pc.clear_y = 1.0                            # без очистки — те же ионы до и после
    for k in range(200):
        pc.add_ion(3 * sx * rng.standard_normal(), 3 * sy * rng.standard_normal(), 0.0, 0.0, 1e3, 0)
    s0 = pc.state()
    dxp, dyp = pc.pass_bunches(np.array([0.0]), np.array([4e9]), np.array([1e-6]), np.array([-2e-6]))
    s1 = pc.state()
    me_mp = 0.51099895069 / 938.27208816
    lhs = np.array([np.sum(s1[:, 4] * 28.0 * (s1[:, 2] - s0[:, 2])), np.sum(s1[:, 4] * 28.0 * (s1[:, 3] - s0[:, 3]))])
    rhs = -4e9 * gamma * me_mp * io.C_LIGHT * np.array([dxp[0], dyp[0]])
    res["momentum_balance_rel"] = float(np.max(np.abs(lhs / rhs - 1)))
    print("баланс импульсов:", res["momentum_balance_rel"], flush=True)
    # 4. частота пробного иона в цуге одинаковых сгустков: ω = c·√(2N r_p/(A·S_b·σy(σx+σy))) (малая амплитуда)
    Sb = lr.Trf * io.C_LIGHT
    Ne0 = 1e9                                                           # CO и CO₂ захвачены (A_c ≈ 10)
    freqs = []
    for A in (28.0, 44.0):
        pc = io.make_point(sx, sy, 1.0, gamma, [(A, 0.0)], n_macro=1, backend="cpp")
        pc.clear_x = pc.clear_y = 1.0
        pc.add_ion(0.0, 0.01 * sy, 0.0, 0.0, 1.0, 0)
        N = 2000
        ys = []
        for k in range(N):
            pc.pass_bunches(np.array([k * lr.Trf]), np.array([Ne0]), np.array([0.0]), np.array([0.0]))
            ys.append(pc.state()[0, 1])
        ys = np.array(ys)
        sp = np.abs(np.fft.rfft(ys * np.hanning(N), 32 * N))
        f_meas = np.fft.rfftfreq(32 * N, lr.Trf)[int(np.argmax(sp[1:])) + 1]
        K = 2 * Ne0 * io.R_P * io.C_LIGHT / (A * sy * (sx + sy))         # Δv = −K·y за пролёт
        dt = lr.Trf
        mu = math.acos(1 - K * dt / 2)                                  # точный набег кик–дрейф за пролёт
        f_map = mu / (2 * math.pi * dt)
        f_smooth = io.C_LIGHT * math.sqrt(2 * Ne0 * io.R_P / (A * Sb * sy * (sx + sy))) / (2 * math.pi)
        freqs.append(dict(A=A, measured=float(f_meas), map_exact=f_map, smooth=f_smooth,
                          calvey_distributed=io.ion_frequency(Ne0, Sb, sx, sy, A)[1]))
        print(f"частота иона A={A}: трекинг {f_meas / 1e6:.3f} МГц / точная карта {f_map / 1e6:.3f} / гладкая "
              f"{f_smooth / 1e6:.3f}", flush=True)
    res["ion_frequency"] = freqs
    # 5. критическая масса: пробные ионы 0,9·A_c и 1,1·A_c
    Ne0 = 4e9
    Ax, Ay = io.critical_mass(Ne0, Sb, sx, sy)
    crit = []                    # порог устойчивости МАЛЫХ колебаний: рост амплитуды пробного иона с 10⁻³·σy
    for fr in (0.8, 0.9, 0.97, 1.03, 1.1, 1.2):
        A = fr * Ay
        pc = io.make_point(sx, sy, 1.0, gamma, [(A, 0.0)], n_macro=1, backend="cpp")
        pc.clear_x = pc.clear_y = 1.0
        pc.add_ion(0.0, 1e-3 * sy, 0.0, 0.0, 1.0, 0)
        amp = 0.0
        for k in range(300):
            pc.pass_bunches(np.array([k * lr.Trf]), np.array([Ne0]), np.array([0.0]), np.array([0.0]))
            amp = max(amp, abs(pc.state()[0, 1]))
        crit.append(dict(A_over_Ac=fr, growth=amp / (1e-3 * sy)))
        print(f"A = {fr}·A_c: рост амплитуды за 300 пролётов ×{amp / (1e-3 * sy):.3g}", flush=True)
    res["critical_mass"] = dict(Ax=Ax, Ay=Ay, runs=crit)
    # 6. линейность по давлению (СИЛА-26, 200 мА, CO, 1 и 2 нТорр, 1 точка, жёсткие сгустки)
    pts = points26(1)
    fill = co.uniform_fill(lr.h, 0.2, lr.T0)
    lin = []
    for P in (1.0, 2.0):
        ringI = io.IonRing(lr, [dict(q) for q in pts], fill, io.MIXES["CO"], P, eps=(lr.eps_x, lr.eps_y), n_macro=5,
                           radiation=False)
        g = _grow(ringI, 600)
        q0 = ringI.points[0]
        Ne = fill[0] / QE
        rz = io.rz_tau_c(Ne, lr.h, lr.Trf * io.C_LIGHT, q0["sx"], q0["sy"], q0["betay"], 28.0,
                         io.cross_section("CO", gamma), io.gas_density(P), gamma) / lr.T0
        lin.append(dict(P=P, growth_per_turn=g["growth"], tau_c_turns=g["tau_c_turns"], tau_c_rz_turns=rz,
                        max_Jy=g["max_Jy"][-1], turn=g["turn"], trace=g["max_Jy"]))
        print(f"давление {P} нТорр: рост {g['growth']:.4e} 1/оборот; τ_c по √t {g['tau_c_turns']} об., по формуле "
              f"Раубенгеймера–Циммермана {rz:.3g} об.  [{time.time() - t0:.0f} с]", flush=True)
    res["pressure_scaling"] = lin
    res["seconds"] = time.time() - t0
    save("validate", res)


def _grow(ringI, turns, every=5):
    """Трекинг и оценка роста max_b √Jy (участок 0,1…3·√εy, как CETASim)."""
    rec = []
    for n in range(turns):
        ringI.step()
        if n % every == 0:
            ax, ay = ringI.amplitudes()
            rec.append((n, float(ay.max()), float(ax.max()), ringI.ions_total()))
    rec = np.array(rec)
    y = rec[:, 1]
    m = (y > 0.1) & (y < 3.0)
    tau_c = None
    if m.sum() >= 4:
        g = float(np.polyfit(rec[m, 0], np.log(y[m]), 1)[0])
        b = float(np.polyfit(np.sqrt(rec[m, 0]), np.log(y[m]), 1)[0])     # линейная теория: ln A ∝ √(t/τ_c)
        tau_c = 1.0 / b ** 2 if b > 0 else None
    else:
        g = co.growth_fit(rec[:, 0], np.maximum(y, 1e-30), (0.5, 1.0))
    return dict(growth=g, tau_c_turns=tau_c, turn=rec[:, 0].tolist(), max_Jy=y.tolist(), max_Jx=rec[:, 2].tolist(),
                ions=rec[:, 3].tolist())


# ============================================================================== СИЛА-26
def sila(n_ip=5, turns=1500):
    t0 = time.time()
    lr, _ = cc.ring26()
    pts = points26(n_ip)
    gamma = lr.E / io.ME_EV
    out = dict(points=pts, eps=[lr.eps_x, lr.eps_y], runs=[])
    Sb = lr.Trf * io.C_LIGHT

    def run(tag, fill, mix, P, fb=(), radiation=True):
        ringI = io.IonRing(lr, [dict(q) for q in pts], fill, io.MIXES[mix], P, eps=(lr.eps_x, lr.eps_y), n_macro=5,
                           feedback=fb, radiation=radiation)
        g = _grow(ringI, turns)
        Ne = fill[fill > 0].mean() / QE
        sx, sy = ringI.points[0]["sx"], ringI.points[0]["sy"]
        row = dict(tag=tag, mix=mix, P=P, I_mA=float(fill.sum() / lr.T0 * 1e3), n_bunches=int((fill > 0).sum()),
                   A_crit=io.critical_mass(Ne, Sb, sx, sy), **g)
        out["runs"].append(row)
        print(f"{tag}: рост {g['growth']:.3e} 1/об. ({1 / max(g['growth'], 1e-12):.0f} об.), max√Jy в конце "
              f"{g['max_Jy'][-1]:.3g}√εy  [{time.time() - t0:.0f} с]", flush=True)

    F = fills(lr.h, 0.2, lr.T0)
    for mix in ("CO", "APS-U", "MAX IV"):
        run(f"200 мА без щелей, {mix}, 1 нТорр", F["без щелей"], mix, 1.0)
    for k in ("щель 10 %", "8 цугов, щели по 2", "16 цугов, щели по 2"):
        run(f"200 мА, {k}, CO, 1 нТорр", F[k], "CO", 1.0)
    for I in (0.01, 0.05):
        run(f"{I * 1e3:g} мА без щелей, CO, 1 нТорр", co.uniform_fill(lr.h, I, lr.T0), "CO", 1.0)
    run("200 мА без щелей, CO, 0,2 нТорр", F["без щелей"], "CO", 0.2)
    taps = co.BunchFeedback.design_taps(lr.nuy % 1.0, 5, 1)
    for gain in (0.002, 0.01):
        fb = co.BunchFeedback("y", gain=gain, taps=taps, delay=1, max_kick=2e-6)
        run(f"200 мА без щелей, CO, 1 нТорр, ОС g = {gain}", F["без щелей"], "CO", 1.0, fb=[fb])
    out["seconds"] = time.time() - t0
    save("sila", out)


def main():
    sys.stdout.reconfigure(encoding="utf-8", line_buffering=True)
    what = sys.argv[1] if len(sys.argv) > 1 else "validate"
    if what in ("validate", "all"):
        validate()
    if what in ("sila", "all"):
        sila()


if __name__ == "__main__":
    main()
