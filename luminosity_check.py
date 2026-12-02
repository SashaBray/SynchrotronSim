# -*- coding: utf-8 -*-
"""Светимость коллайдера и встречные эффекты: сверки synchrotronsim.luminosity и примеры точек встречи.

    py -3.14 luminosity_check.py [validate|fccee|lhc|ilc|ring|all] [--save]     # --save → workspace/results/luminosity/*.json

validate — численный интеграл перекрытия ≡ замкнутым формам: Пивинский (угол, краб, разные пучки, смещения),
           песочные часы (erfc, K0), комбинированный одномерный интеграл; L из макрочастиц ≡ интегралу (статистика).
fccee    — FCC-ee-подобная точка встречи (Z, параметры CDR 2019 по памяти — пример, не паспорт): L, факторы
           снижения (угол Пивинского Φ ≈ 28, песочные часы, crab waist), ξx, ξy, бимштралунг.
lhc      — LHC-подобная протонная (7 ТэВ, номинал): L, F угла, ξ (pp — расталкивание, ξ < 0), краб-резонаторы.
ilc      — ILC-подобная (500 ГэВ, лобовая): бимштралунг Υ, n_γ, δ_B, D_y против опубликованных (TDR) — согласованность.
ring     — игрушечное кольцо конструктора с BeamBeam6D и ВЧ: from_ring (L, ξ), сдвиг частот трекингом ядра против ξ
           и точной линейной формулы, L по макрочастицам, протреканным ядром (без и со встречей).
Параметры коллайдеров — по памяти (CDR/TDR/LHC DR), допущения: равные пучки, гауссовы распределения."""
import json
import math
import os
import sys
import time

import numpy as np

from synchrotronsim import luminosity as lu

OUT = os.path.join("workspace", "results", "luminosity")
SAVE = "--save" in sys.argv
C = 299792458.0


def save(name, d):
    if not SAVE:
        return
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, f"{name}.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(d, f, ensure_ascii=False, indent=1, default=float)
    print(f"  → {p}")


def row(name, val, fmt="{:.4g}", note=""):
    print(f"  {name:<34} {fmt.format(val):>14}  {note}")


# --------------------------------------------------------------------------------------------------- validate
def validate():
    print("== Сверка: численный интеграл ≡ замкнутым формам ==")
    B = lu.Bunch
    out = {}
    b = B(1.0, 1e-5, 1e-6, 1e-2)
    L0 = lu.lumi0(1, 1, 1, 1e-5, 1e-6)
    worst = 0.0
    for phi in (1e-3, 1e-2, 0.1):
        S = lu.crossing_factor(phi, 1e-2, 1e-5)
        e1 = lu.overlap_gaussian(b, b, phi) / (L0 * S) - 1
        e2 = lu.overlap_numeric(b, b, phi) / (L0 * S) - 1
        worst = max(worst, abs(e1), abs(e2))
        print(f"  φ={phi:<6g} Φ={lu.piwinski_angle(phi, 1e-2, 1e-5):7.3f} S={S:.6f}  замкн.форма {e1:+.1e}  "
              f"численно {e2:+.1e}")
    out["piwinski_max_rel"] = worst
    b1 = B(1.0, 1.2e-5, 2e-6, 8e-3, dx=3e-6, dy=1e-6, crab=0.004)
    b2 = B(1.0, 0.8e-5, 1e-6, 1.3e-2, dx=-2e-6, dy=-5e-7, crab=0.004)
    Phi = lu.piwinski_angle(0.01, 8e-3, 1.2e-5, 0.004, 1.3e-2, 0.8e-5)
    cf = (lu.lumi_head_on(1, 1, 1, 1.2e-5, 2e-6, 0.8e-5, 1e-6) / math.sqrt(1 + Phi ** 2)
          * lu.offset_factor(5e-6, 1.5e-6, 1.2e-5, 2e-6, 0.8e-5, 1e-6, Phi))
    e = lu.overlap_numeric(b1, b2, 0.01) / cf - 1
    print(f"  разные пучки + краб + смещения: численно/замкн. − 1 = {e:+.1e}")
    out["unequal_crab_offset"] = e
    for t in (0.3, 1.0, 3.0):
        r = lu.overlap_numeric(B(1, 1e-5, 1e-6, 1e-2, t * 1e-2, t * 1e-2), B(1, 1e-5, 1e-6, 1e-2, t * 1e-2, t * 1e-2)) / L0
        f = lu.overlap_numeric(B(1, 1e-5, 1e-6, 1e-2, 0, t * 1e-2), B(1, 1e-5, 1e-6, 1e-2, 0, t * 1e-2)) / L0
        print(f"  часы t=β*/σz={t}: erfc {lu.hourglass_round(t):.6f} ({r / lu.hourglass_round(t) - 1:+.1e}),  "
              f"K0 {lu.hourglass_flat(t):.6f} ({f / lu.hourglass_flat(t) - 1:+.1e})")
    bh1 = B(1.0, 1e-5, 1e-7, 1e-2, 0.05, 1e-3, dx=2e-6, dy=3e-8)
    bh2 = B(1.0, 1e-5, 1e-7, 1e-2, 0.05, 1e-3, dx=-2e-6, dy=-3e-8)
    for phi in (0.0, 0.005, 0.02):
        n = lu.overlap_numeric(bh1, bh2, phi) / lu.lumi0(1, 1, 1, 1e-5, 1e-7)
        g = lu.geometric_factor(1e-5, 1e-7, 1e-2, phi, 0.05, 1e-3, dx=4e-6, dy=6e-8)
        print(f"  часы+угол+смещения φ={phi}: L/L0 численно {n:.6f}, 1D {g:.6f} ({n / g - 1:+.1e})")
    print("  макрочастицы (2000×2000, κ=0,2, Ричардсон) против интеграла (часы β*y = σz/2, Φ = 2):")
    sx, sy, sz, bx, by = 1e-5, 1e-6, 1e-2, 0.05, 5e-3
    bb = B(1.0, sx, sy, sz, bx, by)
    Ln = lu.luminosity(bb, bb, 1.0, phi=0.002)
    P1 = lu.gaussian_bunch(2000, sx * sx / bx, bx, sy * sy / by, by, sz, seed=11)
    P2 = lu.gaussian_bunch(2000, sx * sx / bx, bx, sy * sy / by, by, sz, seed=12)
    r = lu.luminosity_from_particles(P1, P2, 1.0, 1.0, 1.0, phi=0.002)
    print(f"    интеграл {Ln:.5e}; частицы {r['L']:.5e} ± {r['err']:.1e} ({(r['L'] - Ln) / r['err']:+.2f}σ); "
          f"без Ричардсона {r['L_h'] / Ln - 1:+.3f}")
    out["particles"] = dict(numeric=Ln, particles=r["L"], err=r["err"])
    save("validate", out)


# ------------------------------------------------------------------------------------------------------ FCC-ee
def fccee():
    # FCC-ee Z (CDR 2019, по памяти): 45,6 ГэВ, N = 1,7e11, 16640 сгустков, C = 97,756 км, εx = 0,27 нм, εy = 1 пм,
    # β* = 0,15 м / 0,8 мм, σz = 12,1 мм (с бимштралунгом), полный угол 30 мрад, crab waist. CDR: L ≈ 230e34 см⁻²с⁻¹,
    # ξx/ξy = 0,004/0,133, Φ = 28,5.
    print("== FCC-ee-подобная точка встречи (Z, CDR по памяти) ==")
    E, N, nb, Cm = 45600.0, 1.7e11, 16640, 97756.0
    ex, ey, bx, by, sz, phi = 0.27e-9, 1.0e-12, 0.15, 0.8e-3, 12.1e-3, 0.015
    f = C / Cm
    sx, sy = math.sqrt(ex * bx), math.sqrt(ey * by)
    L0 = lu.lumi0(N, N, f, sx, sy, nb)
    S = lu.crossing_factor(phi, sz, sx)
    bG = lu.Bunch(N, sx, sy, sz)
    bH = lu.Bunch(N, sx, sy, sz, bx, by)
    bW = lu.Bunch(N, sx, sy, sz, bx, by, crab_waist=1.0)
    Lg = lu.luminosity(bG, bG, f, nb, phi, method="gaussian")
    Lh = lu.luminosity(bH, bH, f, nb, phi)
    Lw = lu.luminosity(bW, bW, f, nb, phi)
    g1 = lu.geometric_factor(sx, sy, sz, phi, bx, by)
    xs = lu.xi(N, E, bx, by, sx, sy, sz, phi)
    bs = lu.beamstrahlung(N, E, sx, sy, sz, phi)
    row("σx, σy, мкм", sx * 1e6, "{:.3f}", f"/ {sy * 1e6:.4f}")
    row("Φ Пивинского", lu.piwinski_angle(phi, sz, sx), "{:.2f}", "(CDR 28,5)")
    row("L0 (лоб), см⁻²с⁻¹", L0 * 1e-4, "{:.4e}")
    row("S = 1/√(1+Φ²)", S, "{:.5f}")
    row("L угол (замкн.), см⁻²с⁻¹", Lg * 1e-4, "{:.4e}")
    row("L + песочные часы, см⁻²с⁻¹", Lh * 1e-4, "{:.4e}", f"R_часы = {Lh / Lg:.5f}; 1D: {g1 * L0 / Lh - 1:+.1e}")
    row("L + crab waist, см⁻²с⁻¹", Lw * 1e-4, "{:.4e}", f"× {Lw / Lh:.5f} к часам (CDR ≈ 230e34)")
    row("ξx, ξy", xs[0], "{:.4f}", f"/ {xs[1]:.4f} (CDR 0,004 / 0,133)")
    row("L по ξy (связь L–ξ)", lu.lumi_from_xi(xs[1], by, N, f, E, nb, sy / (sx * math.sqrt(1 + (sz * math.tan(phi) / sx) ** 2))) * 1e-4,
        "{:.4e}", "≡ L угол (без часов)")
    row("Υ_av (поле при перекрытии)", bs["upsilon"], "{:.3e}", f"длина взаимодействия {bs['l_int'] * 1e3:.3f} мм")
    row("n_γ, δ_B за встречу", bs["n_gamma"], "{:.4f}", f"δ_B = {bs['delta_B']:.3e}")
    row("D_x, D_y", bs["D_x"], "{:.3e}", f"/ {bs['D_y']:.3f}")
    save("fccee", dict(L0=L0, S=S, L_gauss=Lg, L_hourglass=Lh, L_crabwaist=Lw, xi=xs, beamstrahlung=bs))


# --------------------------------------------------------------------------------------------------------- LHC
def lhc():
    # LHC номинал (Design Report 2004): 7 ТэВ, N = 1,15e11, 2808 сгустков, f = 11245 Гц, εn = 3,75 мкм, β* = 0,55 м,
    # σz = 7,55 см, полный угол 285 мкрад; L = 1,0e34 см⁻²с⁻¹, F = 0,836; ξ = N·r_p/(4π·εn) ≈ 0,0037 на точку.
    from synchrotronsim import particles as pt
    print("== LHC-подобная протонная точка встречи (номинал) ==")
    E, N, nb, f = 7.0e6, 1.15e11, 2808, 11245.5
    P = pt.PROTON
    g = P.gamma(E)
    eps = 3.75e-6 / math.sqrt(g * g - 1)
    bst, sz, phi = 0.55, 0.0755, 142.5e-6
    s = math.sqrt(eps * bst)
    L0 = lu.lumi0(N, N, f, s, s, nb)
    F = lu.crossing_factor(phi, sz, s)
    bH = lu.Bunch(N, s, s, sz, bst, bst)
    Lh = lu.luminosity(bH, bH, f, nb, phi)
    bC = lu.Bunch(N, s, s, sz, bst, bst, crab=phi)
    Lc = lu.luminosity(bC, bC, f, nb, phi)
    xs = lu.xi(N, E, bst, bst, s, s, sz, phi, particle="proton", opposing_particle="proton")
    x0 = lu.xi(N, E, bst, bst, s, s, particle="proton", opposing_particle="proton")
    row("σ*, мкм", s * 1e6, "{:.2f}", "(16,7)")
    row("L0 (лоб), см⁻²с⁻¹", L0 * 1e-4, "{:.4e}")
    row("F угла (Пивинский)", F, "{:.4f}", f"Φ = {lu.piwinski_angle(phi, sz, s):.3f} (LHC DR: 0,836)")
    row("L угол + часы, см⁻²с⁻¹", Lh * 1e-4, "{:.4e}", f"R_часы = {Lh / (L0 * F):.5f} (≈1,0e34)")
    row("L краб θc = φ, см⁻²с⁻¹", Lc * 1e-4, "{:.4e}", f"L/L0 = {Lc / L0:.5f} (угол снят, остались часы)")
    row("ξ лоб (pp, < 0 — расталкивание)", x0[0], "{:.5f}",
        f"N·r_p/(4π εn) = {N * P.classical_radius / (4 * math.pi * 3.75e-6):.5f}")
    row("ξx, ξy с углом в x", xs[0], "{:.5f}", f"/ {xs[1]:.5f}")
    save("lhc", dict(L0=L0, F=F, L=Lh, L_crab=Lc, xi=xs, xi_head_on=x0))


# --------------------------------------------------------------------------------------------------------- ILC
def ilc():
    # ILC 500 ГэВ (TDR 2013, по памяти): E = 250 ГэВ, N = 2e10, σx = 474 нм, σy = 5,9 нм, σz = 300 мкм, 1312 сгустков
    # × 5 Гц. TDR: Υ_av = 0,062, D_y = 24,6, δ_BS = 4,5 %, n_γ ≈ 1,9 (симуляция GUINEA-PIG с пинчем), L_geo = 0,75e34.
    print("== ILC-подобная точка встречи (бимштралунг, лоб) ==")
    E, N, sx, sy, sz = 250e3, 2e10, 474e-9, 5.9e-9, 300e-6
    L = lu.lumi0(N, N, 5.0, sx, sy, 1312)
    bs = lu.beamstrahlung(N, E, sx, sy, sz)
    row("L геометр., см⁻²с⁻¹", L * 1e-4, "{:.4e}", "(TDR 0,75e34 без пинча)")
    row("Υ_av", bs["upsilon"], "{:.4f}", "(TDR 0,062)")
    row("D_y", bs["D_y"], "{:.2f}", "(TDR 24,6)")
    row("n_γ", bs["n_gamma"], "{:.3f}", "(TDR ≈1,9 — с пинчем)")
    row("δ_B", bs["delta_B"], "{:.4f}", "(TDR 0,045 — с пинчем)")
    row("ħω_c, МэВ", bs["e_crit_mev"], "{:.4g}")
    save("ilc", dict(L=L, beamstrahlung=bs))


# -------------------------------------------------------------------------------------------- кольцо и ядро
def toy_ring(phi, n_slices, N, lid, sx=2e-4, sy=5e-5, sz=1e-2, E=3000.0):
    import ring_cpp as rc
    from synchrotronsim import lattice as lt
    ang = 2 * math.pi / 16
    lat = lt.Lattice("lumi_toy", energy_mev=E, rf=(1.0, 20))
    for i in range(8):
        c = [lt.Drift(0.5), lt.Quad("QF", 0.2, 2.2), lt.Drift(0.3), lt.Bend("B", 1.0, ang), lt.Drift(0.3),
             lt.Quad("QD", 0.2, -2.2), lt.Drift(0.3), lt.Bend("B", 1.0, ang), lt.Drift(0.5)]
        if i == 0:
            c = [lt.BeamBeam6D("IP", N, sx, sy, sz, energy_mev=E, phi=phi, n_slices=n_slices)] + c
        if i == 4:
            c = [lt.Drift(0.25), lt.Cavity("RF", volt_mv=1.0), lt.Drift(0.25)] + c[1:]
        lat.extend(c)
    return rc.CppRing(machine=lat.machine(lid), design_mev=E, nsl=8, apertures=None, backend="ext",
                      rf=dict(volt_mv=1.0, harmonic=20, phase_deg=180.0))


def ring():
    import ring_analysis as ra
    print("== Кольцо конструктора с BeamBeam6D (3 ГэВ e−, ВЧ 1 МВ) ==")
    out = {}
    for k, (phi, ns, N) in enumerate(((0.0, 1, 1e9), (0.02, 61, 1e9), (0.02, 61, 3e9))):
        r = toy_ring(phi, ns, N, 7100 + k)
        try:
            t = time.time()
            res = lu.from_ring(r)
            tr = lu.tune_shift_tracking(r, n_turns=2048)
            xs = (res["xi_x"], res["xi_y"])
            lin = [lu.tune_from_xi(n0, x) for n0, x in zip(tr["nu0"], xs)]
            print(f"  φ={phi}, N={N:.0e}: Φ={res['Phi']:.3f}, L={res['L']:.4e} м⁻²с⁻¹ (S={res['S']:.5f}, "
                  f"R={res['R']:.6f}), N сильного из bb6_K = {res['params']['strong'].n_particles:.6e}")
            for i, pl in enumerate("xy"):
                print(f"    {pl}: Δν трекинг {tr['dnu'][i]:+.6f}  матрица {tr['dnu_matrix'][i]:+.6f}  ξ {xs[i]:+.6f} "
                      f"(трек/ξ = {tr['dnu'][i] / xs[i]:.4f})  точн. линейная {lin[i]:+.6f} "
                      f"(трек/лин = {tr['dnu'][i] / lin[i]:.4f})")
            print(f"    ξ через lenses.tune_shift: {res['xi_lenses'][0]:+.6f} / {res['xi_lenses'][1]:+.6f}  "
                  f"[{time.time() - t:.1f} с]")
            out[f"phi{phi}_N{N:.0e}"] = dict(L=res["L"], Phi=res["Phi"], xi=xs, dnu_track=tr["dnu"],
                                             dnu_matrix=tr["dnu_matrix"], dnu_lin=lin)
        finally:
            r.close()
    # L из макрочастиц, протреканных ядром: сгусток, согласованный по 6D-матрице оборота без встречи
    # (beam.matched_gaussian: с ВЧ и дисперсией в точке встречи есть связь x–z), 300 оборотов без встречи и 40 —
    # со встречей (61 срез — дорого); интеграл — по Bunch с σ = √(εβ + (σδη)²) без связи x–z
    from synchrotronsim import beam as bm
    r = toy_ring(0.02, 61, 3e9, 7110)
    try:
        p = lu.ip_params(r)
        T, j = p["twiss"], p["row"]
        with lu._KOff(r, j):
            M6 = ra.one_turn_matrix(r, orbit=np.zeros(6))[1]
            tw = ra.twiss(r)
        Qs = sorted(abs(np.angle(np.linalg.eigvals(M6))) / (2 * math.pi))[0]
        sz = 1e-2
        sd = 2 * math.pi * Qs * sz / (float(tw["alphac"]) * float(r.circumference))
        ex, ey = (2e-4) ** 2 / T["betax"], (5e-5) ** 2 / T["betay"]     # слабый — как сильный по размеру
        res = lu.from_ring(r, emit_x=ex, emit_y=ey, sigma_delta=sd)
        w, s = res["params"]["weak"], res["params"]["strong"]
        M = 1200
        Pw = bm.matched_gaussian(M6, M, (ex, ey, sd * sz), seed=5)
        big = 1e6
        Ps = lu.gaussian_bunch(M, s.sigma_x ** 2 / big, big, s.sigma_y ** 2 / big, big, s.sigma_z, seed=6)
        kw = dict(f_rev=res["f_rev"], N1=w.n_particles, N2=s.n_particles, phi=p["phi"])
        r0 = lu.luminosity_from_particles(Pw, Ps, **kw)
        with lu._KOff(r, j):
            Pt = r.track(Pw, 300)
        r1 = lu.luminosity_from_particles(Pt, Ps, **kw)
        Pb = r.track(Pw, 40)
        r2 = lu.luminosity_from_particles(Pb, Ps, **kw)
        print(f"  L из макрочастиц (M={M}), интеграл {res['L']:.4e}:")
        for name, rr in (("старт", r0), ("300 об. без встречи", r1), ("40 об. со встречей", r2)):
            print(f"    {name:<22} {rr['L']:.4e} ± {rr['err']:.1e}  ({(rr['L'] - res['L']) / rr['err']:+.2f}σ)")
        out["particles"] = dict(L=res["L"], start=r0["L"], no_bb=r1["L"], with_bb=r2["L"], err=r0["err"])
    finally:
        r.close()
    save("ring", out)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    what = args[0] if args else "all"
    t = time.time()
    for name, fn in (("validate", validate), ("fccee", fccee), ("lhc", lhc), ("ilc", ilc), ("ring", ring)):
        if what in (name, "all"):
            fn()
    print(f"[{time.time() - t:.1f} с]")


if __name__ == "__main__":
    main()
