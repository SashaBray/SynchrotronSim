# -*- coding: utf-8 -*-
"""Спин и поляризация (инструмент 13 обзора): сверки synchrotronsim.spin и опыт на реш. 26.

    py -3.14 spin_check.py [validate|sila26|scan|rd|particles|all]     # → workspace/results/spin/*.json (отчёт: spin_report.py)

validate — 1) спиновый тюн идеального кольца ≡ aγ (без ВЧ) и aγ·(1+δ_s) (с ВЧ); 2) поворот на элементе ≡ интегрированию
           Т-БМТ по спирали (RK4) с наклоном к полю (член B∥); 3) ДК идеального кольца ≡ СТ, I3 ≡ интегралам
           излучения ring_matrix, константа τ_СТ ≡ 98,66 с·ρ²R/E⁵; 4) инвариантность n(z) = n0 + W·z (SLIM) на Сибири с ошибками;
           5) Фруассар–Стора в модели деполяризатора; 6) Монте-Карло с квантовым СИ ядра: нормировка шума (σδ),
           инвариантность без шума, деполяризация на синхротронном сателлите целого резонанса против линейной ДК.
sila26   — τ и P Соколова–Тернова/ДК при 6 и 3 ГэВ, вклады основных диполей, антибендов и полюсов ИД.
scan     — реш. 26 с ошибками (допуски ×0,1, без коррекции): P_ДК и τ_dep по энергии 5,8–6,2 ГэВ (спиновые резонансы).
rd       — калибровка энергии резонансной деполяризацией (модель за оборот): линия деполяризации по частоте.
particles — протон, антипротон, дейтрон (G < 0), гелион, мюон, электрон на протонном FODO: ν ≡ Gγ (матрица оборота
           и трекинг спина).
"""
import json
import math
import os
import sys
import time

os.environ.setdefault("SS_SECTOR", "1")
import numpy as np

import ring_analysis as ra
import ring_cpp as rc
from synchrotronsim import spin as sp

OUT = os.path.join("workspace", "results", "spin")
SCR = os.path.join("workspace", "results", "spin", "ws")
SIB = dict(lattice=2, start_before_first_m=1.4335, design_mev=2500.0)
SIB_RF = dict(volt_mv=1.8, harmonic=75, phase_deg=165.0)
S26_RF = dict(volt_mv=8.0, harmonic=1296, phase_deg=165.0)


def save(name, d):
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, f"{name}.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(d, f, ensure_ascii=False, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    print(f"  → {p}")


def error_ws(lattice, seed, f):
    import errors as errmod
    import co_existence as ce
    os.makedirs(SCR, exist_ok=True)
    return errmod.perturbed_workspace(lattice, seed, ce.scale(errmod.load_tolerances(), f),
                                      os.path.join(SCR, f"l{lattice}_s{seed}_f{f:g}"))


# ---------------------------------------------------------------- validate
def validate():
    out = {}
    tunes = []
    for name, kw, rf in (("Сибирь-2", SIB, SIB_RF), ("СИЛА-26", dict(lattice=26, design_mev=6000.0), S26_RF)):
        for with_rf in (False, True):
            r = rc.CppRing(nsl=8, radiation="off", apertures=None, rf=(rf if with_rf else None), **kw)
            try:
                s = sp.SpinRing(r)
                co = np.asarray(ra.closed_orbit(r, dims=6 if with_rf else 4), float)
                b = s.closed_orbit_spin(co)
                tunes.append(dict(ring=name, rf=with_rf, ag=s.ag, nu=b["nu"], delta_s=float(co[5]),
                                  diff=float(b["nu"] - s.ag * (1 + co[5]))))
            finally:
                r.close()
    out["tunes"] = tunes
    # поворот на элементе против RK4 по спирали
    rows = []
    ag = 13.6; a_gm1 = sp.A_E * (ag / sp.A_E - 1)
    rng = np.random.default_rng(1)
    for yp, phi in ((0.0, 0.25), (1e-3, 0.03), (0.01, 0.25), (0.05, 0.4)):
        v_in = np.array([0.0, 1.0, yp]); v_in /= np.linalg.norm(v_in)
        b_ = np.array([0.0, 0.0, 1.0])
        S0 = rng.normal(size=3); S0 /= np.linalg.norm(S0)
        Sref, v_out = sp.helix_spin_exact(S0, v_in, b_, phi, ag, a_gm1, n_steps=4000)
        rr = sp.element_rotations(v_in[None], v_out[None], np.array([0, 1.0, 0])[None], np.array([ag]), np.array([a_gm1]))
        S = S0.copy()
        for (k, c, s_) in ((rr[0][0], rr[1][0], rr[2][0]), (rr[3][0], rr[4][0], rr[5][0])):
            S = S * c + np.cross(k, S) * s_ + k * (k @ S) * (1 - c)
        k = np.cross(v_in, v_out); sn = np.linalg.norm(k); an = math.atan2(sn, v_in @ v_out) * (1 + ag); k = k / sn
        Sm = S0 * math.cos(an) + np.cross(k, S0) * math.sin(an) + k * (k @ S0) * (1 - math.cos(an))
        rows.append(dict(yp=yp, phi=phi, exact=float(np.max(np.abs(S - Sref))), minimal_axis=float(np.max(np.abs(Sm - Sref)))))
    out["helix"] = rows
    # ДК идеального кольца = СТ; τ_СТ против изомагнитной формулы (Сибирь — один тип диполя)
    r = rc.CppRing(nsl=8, radiation="off", apertures=None, rf=SIB_RF, **SIB)
    try:
        s = sp.SpinRing(r)
        co = np.asarray(ra.closed_orbit(r, dims=6), float)
        P = s.polarization(s.linear(co))
        import ring_matrix as rmx
        ri = rmx.radiation_integrals(r)
        tau_1gev = 1.0 / (sp.C_ST * (1000.0 / sp.ME_MEV) ** 5)          # ρ = R = 1 м, 1 ГэВ: учебные 98,66 с
        out["st"] = dict(P_DK=P["P_DK"], P_ST=P["P_ST"], tau_DK=P["tau_DK"], tau_ST=P["tau_ST"], I3=P["I3"],
                         I3_radint=float(ri["I3"]), tau_1gev=tau_1gev)
    finally:
        r.close()
    # инвариантность n(z): Сибирь с ошибками, частица с отклонением — спин из n(z) остаётся у n(z), из n0 — прецессирует
    ws = error_ws(2, 7, 1.0)
    r = rc.CppRing(nsl=8, radiation="off", apertures=None, rf=SIB_RF, ws=ws, **SIB)
    try:
        s = sp.SpinRing(r, energy_mev=2620.0)
        co = np.asarray(ra.closed_orbit(r, dims=6), float)
        lin = s.linear(co)
        base = lin["base"]; W = lin["W"]
        dz = np.array([[2e-4, 0, 1e-4, 0, 0, 5e-4], [2e-4, 0, 1e-4, 0, 0, 5e-4]])
        n_z = base["n0"] + (W.T @ np.array([base["m0"], base["l0"]])).T @ dz[0]
        n_z /= np.linalg.norm(n_z)
        S = s.to_global(np.array([[n_z], [base["n0"]]]))
        Zt, St = s.track(co + dz, S, 300)
        a, b = s.deviation_at_plane(lin, Zt, St[:, :, 0])
        dev = np.sqrt(a * a + b * b)
        out["invariance"] = dict(dz=dz[0], Wz=float(np.linalg.norm(n_z - base["n0"])), from_nz=float(dev[0].max()),
                                 from_n0=float(dev[1].max()), d2=float(np.sum(W[:, 5] ** 2)), E=2620.0)
    finally:
        r.close()
    # Фруассар–Стора (модель деполяризатора без энергоразброса)
    fs = []
    f0 = 1.0
    nu0 = 0.3
    ag_ = 13.6
    kick = 1e-3
    eps = (1 + ag_) * kick / (4 * math.pi)                         # сила резонанса от радиального ВЧ-поля
    for val in (0.1, 0.3, 0.7, 1.5, 3.0):                          # π·ε²/(2α)
        alpha = math.pi * eps * eps / (2 * val)
        sweep = 2 * math.pi * alpha                                 # тюн за оборот
        n_turns = int(0.2 / sweep)                                   # окно ±0,1 ≈ ±86ε (конечное окно даёт ±(ε/Δ))
        f_start = (1 - nu0) - sweep * n_turns / 2
        res = sp.depolarizer_model(nu0, f0, n_turns, kick, f_start, sweep_hz_per_turn=sweep, ag=ag_)
        fs.append(dict(kick=kick, sweep=sweep, eps=eps, alpha=alpha, track=float(np.mean(res["Py"][-n_turns // 20:])),
                       formula=sp.froissart_stora(eps, alpha)))
    out["froissart_stora"] = fs
    out["montecarlo"] = montecarlo()
    print(f"[A] тюн: {', '.join(f'{t_["ring"]} {"ВЧ" if t_["rf"] else "без ВЧ"} {t_["diff"]:.1e}' for t_ in tunes)}")
    print(f"    спираль: точная {max(r_['exact'] for r_ in rows):.1e}, минимальная ось до {max(r_['minimal_axis'] for r_ in rows):.1e}")
    st = out["st"]
    print(f"    ДК идеальной Сибири P {st['P_DK']:.6f} (СТ {st['P_ST']:.6f}), τ {st['tau_DK']:.2f} с; I3 {st['I3']:.6e} против "
          f"интегралов излучения {st['I3_radint']:.6e}; константа τ(1 ГэВ, ρ=R=1 м) {st['tau_1gev']:.3f} с (учебн. 98,66)")
    iv = out["invariance"]
    print(f"    n(z): |W·z| {iv['Wz']:.2e}; спин из n(z) уходит от n(z) до {iv['from_nz']:.1e}, из n0 — до {iv['from_n0']:.1e}")
    for f_ in fs:
        print(f"    Фруассар–Стора ε {f_['eps']:.2e} α {f_['alpha']:.2e}: трекинг {f_['track']:+.4f}, формула {f_['formula']:+.4f}")
    mc = out["montecarlo"]
    print(f"    Монте-Карло (Сибирь с ошибками, {mc['E']:.0f} МэВ): σδ {mc['sigma_delta_mc']:.3e} против интегралов излучения "
          f"{mc['sigma_delta0']:.3e}; без шума отклонение от n(z) ≤ {mc['nonoise_max']:.1e}; ν {mc['nu']:.4f} = 6 + "
          f"{mc['sideband']:.2f}·ν_s (ν_s {mc['nus']:.5f}); τ_dep МК {mc['tau_mc']:.0f} ± {mc['tau_mc_err']:.0f} с против ДК "
          f"{mc['tau_dk']:.0f} с")
    save("validate", out)
    return out


def montecarlo(E=2660.0, n_part=64, turns=4000, seed=7):
    """Монте-Карло с квантовым СИ ядра (Сибирь с ошибками). Сверяется: 1) нормировка шума — равновесный σδ против
    интегралов излучения (тот же коэффициент N⟨u²⟩/E² входит в член деполяризации ДК: 1/τ_dep = ½·|d|²·N⟨u²⟩/E²);
    2) без шума (mean) спины из n(z) у пучка равновесного размера остаются у n(z) (SLIM-инвариантность при затухании).
    Измеряется: рост ⟨α² + β²⟩ относительно n(z) = n0 + W·z (= 2t/τ_dep в линейной теории). У E = 2660 МэВ спиновый
    тюн 6,036 — на 4-м синхротронном сателлите целого резонанса 6 + 4·ν_s: высшие сателлиты линейная теория ДК не
    содержит, Монте-Карло — да."""
    import ring_matrix as rmx
    ws = error_ws(2, seed, 1.0)
    kw = dict(SIB); kw["design_mev"] = E
    rm = rc.CppRing(nsl=8, radiation="mean", apertures=None, rf=SIB_RF, ws=ws, **kw)
    try:
        sm = sp.SpinRing(rm)
        co = np.asarray(ra.closed_orbit(rm, dims=6), float)
        lin = sm.linear(co)
        P = sm.polarization(lin)
        base, W = lin["base"], lin["W"]
        sd0 = float(rmx.radiation_integrals(rm)["Sdelta0"])
        w_ = np.linalg.eigvals(lin["M"])
        nus = float(np.min(np.abs(np.angle(w_))) / (2 * math.pi))
        # без шума: пучок с отклонениями, спин из n(z)
        rng = np.random.default_rng(3)
        dz = rng.normal(0, [1e-3, 1e-4, 2e-5, 2e-6, 1e-3, sd0], (32, 6))
        nz = base["n0"][None] + (dz @ W.T) @ np.array([base["m0"], base["l0"]])
        nz /= np.linalg.norm(nz, axis=1, keepdims=True)
        Zt, St = sm.track(co + dz, sm.to_global(nz)[:, None], 1500)
        a0, b0 = sm.deviation_at_plane(lin, Zt, St[:, :, 0])
        q0 = np.mean(a0 * a0 + b0 * b0, axis=0)
    finally:
        rm.close()
    rq = rc.CppRing(nsl=8, radiation="quantum", apertures=None, rf=SIB_RF, ws=ws, **kw)
    try:
        sq = sp.SpinRing(rq)
        Z = np.repeat(co[None], n_part, axis=0)
        S = np.repeat(sq.to_global(base["n0"])[None, None], n_part, axis=0)
        t0 = time.time()
        Zt, St = sq.track(Z, S, turns, group=16)
        a, b = sm.deviation_at_plane(lin, Zt, St[:, :, 0])
        q = a * a + b * b
        m2 = np.mean(q, axis=0)
        tt = (np.arange(turns) + 1) * sq.C / 299792458.0
        sel = slice(turns // 2, None)                                     # после выхода на равновесный размер
        k = np.polyfit(tt[sel], m2[sel], 1)[0]
        ks = [np.polyfit(tt[sel], np.mean(q[i::8], axis=0)[sel], 1)[0] for i in range(8)]
        tau = 2.0 / k
        err = tau * float(np.std(ks) / math.sqrt(8) / k)
        sd_mc = float(np.std(Zt[:, turns // 2:, 5] - np.mean(Zt[:, turns // 2:, 5])))
        lost = int(np.sum(~np.isfinite(Zt[:, -1, 0])))
    finally:
        rq.close()
    return dict(E=E, n_part=n_part, turns=turns, tau_mc=tau, tau_mc_err=err, tau_dk=P["tau_dep"], d2=P["d2_weighted"],
                nu=P["nu"], nus=nus, sideband=(P["nu"] - round(P["nu"])) / nus, sigma_delta_mc=sd_mc, sigma_delta0=sd0,
                nonoise_max=float(np.max(q0)), nonoise_end=float(q0[-1]), m2=m2[::10], lost=lost, seconds=time.time() - t0)


# ---------------------------------------------------------------- реш. 26
def sila26():
    out = {}
    for E in (6000.0, 3000.0):
        r = rc.CppRing(lattice=26, design_mev=E, nsl=8, radiation="off", apertures=None, rf=S26_RF)
        try:
            s = sp.SpinRing(r)
            co = np.asarray(ra.closed_orbit(r, dims=6), float)
            lin = s.linear(co)
            P = s.polarization(lin)
            devs = [str(m.dev) for m in r.mags]
            th = np.array([float(m.theta0) for m in r.mags])
            w = s.L * s.h ** 3
            is_id = np.array([d.split("_")[-1] in ("UPM", "UPP", "UE0", "UE1") for d in devs])
            main = th < 0                                   # знак основного изгиба кольца (−θ0 в описании ядра)
            if np.sum(w[th > 0] * (~is_id[th > 0])) > np.sum(w[th < 0] * (~is_id[th < 0])):
                main = th > 0
            groups = dict(main=(~is_id) & main & (s.h > 0), reverse=(~is_id) & (~main) & (s.h > 0), id=is_id & (s.h > 0))
            parts = {k: dict(I3=float(np.sum(w[m])), n=int(np.sum(m))) for k, m in groups.items()}
            I3 = float(np.sum(w))
            # P без ИД и без антибендов — по тем же весам (d = 0 у идеального кольца)
            sgn = np.where(groups["main"], 1.0, -1.0)
            P_noid = sp.P_ST * np.sum((w * sgn)[~is_id]) / np.sum(w[~is_id])
            P_main = sp.P_ST
            g5 = (E / sp.ME_MEV) ** 5
            tau_noid = 1.0 / (sp.C_ST * g5 * np.sum(w[~is_id]) / s.C)
            out[f"{int(E)}"] = dict(E=E, nu=P["nu"], P_ST=P["P_ST"], P_DK=P["P_DK"], tau_ST=P["tau_ST"], tau_DK=P["tau_DK"],
                                    I3=I3, parts=parts, P_noid=float(P_noid), tau_noid=float(tau_noid), d2_max=P["d2_max"])
            print(f"[26] E {E / 1e3:.0f} ГэВ: aγ {s.ag:.4f}; τ_СТ {P['tau_ST'] / 60:.1f} мин; P {P['P_DK'] * 100:.2f} % "
                  f"(основные {parts['main']['n']}, обратные {parts['reverse']['n']}, полюса ИД {parts['id']['n']}: доли I3 "
                  f"{parts['main']['I3'] / I3:.3f}/{parts['reverse']['I3'] / I3:.3f}/{parts['id']['I3'] / I3:.3f}); без ИД — P "
                  f"{P_noid * 100:.2f} %, τ {tau_noid / 60:.1f} мин")
        finally:
            r.close()
    save("sila26", out)
    return out


def scan(f=0.1, seed=7, energies=None):
    energies = np.linspace(5800, 6200, 81) if energies is None else energies
    ws = error_ws(26, seed, f)
    r = rc.CppRing(lattice=26, design_mev=6000.0, nsl=8, radiation="off", apertures=None, rf=S26_RF, ws=ws)
    rows = []
    try:
        co = np.asarray(ra.closed_orbit(r, dims=6), float)
        el = r.track_elements(co[None])[0]
        orbit = dict(x=float(np.std(el[:, 0])), y=float(np.std(el[:, 2])))
        try:
            _, M = ra.one_turn_matrix(r)
            tunes = [float(x) for x in ra.tunes_from_matrix(M)]
        except Exception:                                              # noqa: BLE001
            tunes = None
        t0 = time.time()
        for E in energies:
            s = sp.SpinRing(r, energy_mev=float(E))
            P = s.polarization(s.linear(co))
            rows.append(dict(E=float(E), ag=s.ag, nu=P["nu"], P_DK=P["P_DK"], tau_DK=P["tau_DK"], tau_dep=P["tau_dep"],
                             d2=P["d2_weighted"]))
        print(f"[скан] {len(energies)} энергий за {time.time() - t0:.0f} с; орбита y {orbit['y'] * 1e6:.1f} мкм; "
              f"P_ДК при 6 ГэВ {[q['P_DK'] for q in rows if abs(q['E'] - 6000) < 1e-6][0] * 100:.2f} %, минимум "
              f"{min(q['P_DK'] for q in rows) * 100:.2f} % ")
    finally:
        r.close()
    out = dict(f=f, seed=seed, orbit=orbit, tunes=tunes, rows=rows)
    save("scan", out)
    return out


def rd(E=6000.0, n_part=400, turns=40000, kick=2e-5, n_freq=121):
    """Резонансная деполяризация реш. 26 (модель за оборот): спиновый тюн aγ(1+δ_s), энергоразброс σδ, синхротронный
    тюн ν_s; деполяризатор — радиальное поле с углом kick; P после turns оборотов на фиксированной частоте."""
    from synchrotronsim import dualrf as dr
    C = 1110.0886397769
    f0 = 299792458.0 / C
    ag = sp.agamma(E)
    sd = 1.1053e-3
    m = dr.DoubleRF(E, 2.605823, 5.1266e-5, C, 1296, 8.0, sd)
    nus = math.sqrt(1296 * m.eta * 8.0 * abs(math.cos(m.phi1)) / (2 * math.pi * E))
    frac = ag - math.floor(ag)
    fc = (1 - frac) * f0                                          # линия f0·(1 − {ν})
    width = 4 * ag * sd * f0
    freqs = np.linspace(fc - width, fc + width, n_freq)
    rows = []
    t0 = time.time()
    for fk in freqs:
        res = sp.depolarizer_model(ag, f0, turns, kick, fk, sigma_delta=sd, nus=nus, n_part=n_part, ag=ag)
        rows.append(dict(f=float(fk), P=float(res["Py"][-1])))
    fine = []
    for fk in np.linspace(fc - 1500.0, fc + 1500.0, 61):          # тонкий скан: центральная линия и сателлиты ±ν_s·f0
        res = sp.depolarizer_model(ag, f0, turns, kick, fk, sigma_delta=sd, nus=nus, n_part=n_part, ag=ag)
        fine.append(dict(f=float(fk), P=float(res["Py"][-1])))
    pf = np.array([q["P"] for q in fine]); ff = np.array([q["f"] for q in fine]) - fc
    half = ff[pf < 0.5 * (1 + pf.min())]
    fwhm = float(half.max() - half.min()) if half.size else float("nan")
    print(f"[РД] {n_freq + 61} частот × {turns} оборотов за {time.time() - t0:.0f} с; линия f0(1 − {{aγ}}) = {fc:.1f} Гц, "
          f"ν_s {nus:.5f}; минимум P {min(q['P'] for q in rows + fine):.3f}; ширина центральной линии (по половине глубины) "
          f"{fwhm:.0f} Гц ≙ {fwhm * E / (ag * f0) * 1e3:.2f} кэВ")
    out = dict(E=E, ag=ag, f0=f0, fc=fc, nus=nus, sigma_delta=sd, kick=kick, turns=turns, rows=rows, fine=fine,
               fwhm_hz=fwhm, dE_per_hz=E / (ag * f0))             # δE/δf: f = f0(1 − {aγ}) ⇒ dE = −E·df/(aγ·f0)
    save("rd", out)
    return out


# ---------------------------------------------------------------- частицы (протон, дейтрон, …)
def particles(save_out=True, turns=10):
    """Спиновый тюн плоского протонного FODO (ramp_check.fodo_proton) у разных частиц: ось n0, ν по матрице оборота
    и угол поворота горизонтального спина за оборот трекингом против Gγ (G — аномалия частицы, γ — по её массе).
    Дейтрон и гелион — G < 0 (спин вращается против орбиты). Адроны: Соколов–Тернов не применим (τ = ∞)."""
    import ramp_check as rk
    M = rk.fodo_proton().machine(931)
    rows = []
    for name, pc in (("proton", 1500.0), ("proton", 3000.0), ("deuteron", 2000.0), ("antiproton", 1500.0),
                     ("helion", 3000.0), ("muon", 1500.0), ("electron", 1500.0)):
        r = rc.CppRing(machine=M, design_mev=pc, nsl=16, backend="ext", particle=name, start_before_first_m=1.0,
                       apertures=None, radiation="off")
        try:
            s = sp.SpinRing(r)
            co = np.asarray(ra.closed_orbit(r, dims=4), float)
            b = s.closed_orbit_spin(co)
            ag = sp.agamma(pc, name)
            S = s.to_global(np.array([[1.0, 0.0, 0.0]]))[None]
            ang = []
            for _ in range(int(turns)):
                _, S = s.turn(co[None], S)
                loc = s.to_local(S[0, 0])
                ang.append(math.atan2(loc[2], loc[0]))
            # накопленный угол за turns оборотов против 2π·Gγ·turns (по модулю 2π — разворачиваем)
            tot = float(np.sum(np.diff(np.unwrap([0.0] + ang))))
            want = 2 * math.pi * ag * turns
            want = tot + ((want - tot + math.pi) % (2 * math.pi) - math.pi)
            rows.append(dict(particle=name, pc_mev=pc, G=float(sp._part(name)[1]), agamma=ag, nu=b["nu"],
                             d_nu=b["nu"] - ag, n0=b["n0"], angle_turn=ang[0], d_angle_total=tot - want,
                             lepton=sp.is_lepton(name)))
            print(f"{name:10s} p0c {pc:6.0f} МэВ: Gγ {ag:+.12f}, ν {b['nu']:+.12f} (Δ {b['nu'] - ag:+.1e}), "
                  f"угол за {turns} об. − 2π·Gγ·N = {tot - want:+.1e} рад", flush=True)
        finally:
            r.close()
    if save_out:
        save("particles", dict(rows=rows))
    return rows


def main():
    sys.stdout.reconfigure(encoding="utf-8", line_buffering=True)
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("particles", "all"):
        particles()
    if what in ("validate", "all"):
        validate()
    if what in ("sila26", "all"):
        sila26()
    if what in ("scan", "all"):
        scan()
    if what in ("rd", "all"):
        rd()


if __name__ == "__main__":
    main()
