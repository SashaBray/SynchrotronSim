# -*- coding: utf-8 -*-
"""Эталон 2. Двойная ВЧ: удлинение сгустка гармоническим резонатором в плоском потенциале.
Статьи: SOLEIL II, arXiv:2412.06539 (гармонический резонатор 4-й гармоники — удлинение и Тушек +65 %); теория
плоского потенциала — Hofmann & Myers (1980). Здесь — кольцо из конструктора (3 ГэВ, быстрое затухание), основной
резонатор и гармонический (3h) ОТДЕЛЬНЫМИ элементами со своими параметрами (lt.Cavity(…, harmonic=60, phase_deg=…)),
трекинг ядра с квантовым излучением до равновесия.

Эталоны: σδ — радиационные интегралы (rad.Sdelta0); σt одной ВЧ и с гармоническим — равновесие Хаиссински
(synchrotronsim.dualrf; σδ — из трекинга, чтобы сверять именно продольный потенциал). Рост σδ с гармоническим —
6D-эффект резонаторов в дисперсионном месте этой игрушки (у неё дисперсия всюду, αc ≈ 0,24): показывается, не сверяется.

    py -3.14 examples/papers/double_rf_flat_potential.py
"""
import math
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, ROOT)

import numpy as np

C = 299792458.0


def lattice(E=3000.0, ncell=8, V1=6.0, h=20):
    from synchrotronsim import lattice as lt
    ang = 2 * math.pi / (2 * ncell)
    lat = lt.Lattice("double_rf", energy_mev=E, rf=(V1, h))
    for i in range(ncell):
        c = [lt.Drift(0.5), lt.Quad("QF", 0.2, 2.5), lt.Drift(0.3), lt.Bend("B", 1.0, ang), lt.Drift(0.3),
             lt.Quad("QD", 0.2, -2.5), lt.Drift(0.3), lt.Bend("B", 1.0, ang), lt.Drift(0.5)]
        if i == 0:                                                  # основной и гармонический — рядом
            c = [lt.Drift(0.25), lt.Cavity("RF", volt_mv=V1), lt.Drift(0.05),
                 lt.Cavity("HC", volt_mv=0.0, harmonic=3 * h, phase_deg=0.0), lt.Drift(0.2)] + c[1:]
        lat.extend(c)
    return lat


FAST = dict(n_particles=400, turns=2000, chunk=250)                      # быстрый прогон (тесты, run_all --fast)


def run(n_particles=1000, turns=4000, chunk=500, E=3000.0, V1=6.0, h=20, n=3, seed=1, lattice_id=1900):
    from synchrotronsim import response as rs, match, dualrf
    import ring_analysis as ra
    m = lattice(E, V1=V1, h=h).machine(lattice_id)
    r0 = rs.make_ring(m, nsl=8, radiation="mean", rf=True)
    v = match.values(r0, ["rad.U0", "rad.Sdelta0", "rad.alphac"])
    U0, sd, ac, Cc = float(v["rad.U0"][0]), float(v["rad.Sdelta0"][0]), float(v["rad.alphac"][0]), r0.circumference
    r0.close()
    fp = dualrf.flat_potential(V1, U0, n)
    out = dict(U0=U0, sigma_delta0=sd, alphac=ac, flat=fp, cases={})
    co0 = None
    for case in ("single", "flat"):
        phi1 = None if case == "single" else fp["phi1"]
        base = dualrf.DoubleRF(E, U0, ac, Cc, h, V1, sd, phi1=phi1,
                               active=None if case == "single" else dict(n=n, V_mv=fp["Vh"], phi=fp["phih"]))
        phi1 = base.phi1
        rq = rs.make_ring(m, nsl=8, radiation="quantum", rf=dict(volt_mv=V1, harmonic=h, phase_deg=math.degrees(phi1)),
                          seed=seed)
        cav = {c["id"]: c for c in rq.cavities()}
        hc = next(k for k in cav if k.startswith("HC"))
        if case == "flat":
            rq.set_cavity(hc, volt_mv=fp["Vh"], phase_deg=math.degrees(fp["phih"]), harmonic=n * h)
        else:
            rq.set_cavity(hc, volt_mv=0.0)
        if co0 is None:                                             # старт — около 6D-равновесия одной ВЧ
            rm = rs.make_ring(m, nsl=8, radiation="mean", rf=dict(volt_mv=V1, harmonic=h, phase_deg=math.degrees(phi1)))
            rm.set_cavity(hc, volt_mv=0.0)
            co0 = ra.closed_orbit(rm, dims=6)
            rm.close()
        g = np.random.default_rng(seed)
        Z = np.tile(co0, (n_particles, 1))
        Z[:, 5] += sd * g.standard_normal(n_particles)
        Z[:, 4] += base.solve()["sigma_t0"] * C * g.standard_normal(n_particles)
        hist = []
        for k in range(turns // chunk):
            Z = rq.track(Z, chunk, chunk * k)
            a = Z[np.all(np.isfinite(Z), 1)]
            hist.append((np.std(a[:, 4]) / C, np.std(a[:, 5]), len(a)))
        rq.close()
        tail = hist[len(hist) // 2:]                                 # вторая половина — равновесие
        st, sdd = float(np.mean([x[0] for x in tail])), float(np.mean([x[1] for x in tail]))
        sd_err = float(np.std([x[0] for x in tail]) / math.sqrt(len(tail)))
        hs = dualrf.DoubleRF(E, U0, ac, Cc, h, V1, sdd, phi1=phi1,   # Хаиссински при σδ трекинга
                             active=None if case == "single" else dict(n=n, V_mv=fp["Vh"], phi=fp["phih"])).solve()
        out["cases"][case] = dict(sigma_t=st, sigma_t_err=sd_err, sigma_delta=sdd, haissinski=float(hs["sigma_t"]),
                                  lengthening=float(hs["lengthening"]), alive=hist[-1][2], history=hist)
    s, f = out["cases"]["single"], out["cases"]["flat"]
    stat = 2.5 / math.sqrt(n_particles)                               # статистика σ: ~1/√(2N), с запасом
    out["checks"] = [
        dict(name="σδ одной ВЧ: трекинг / интегралы", value=s["sigma_delta"], reference=sd,
             rel=abs(s["sigma_delta"] / sd - 1), ok=abs(s["sigma_delta"] / sd - 1) < stat + 0.01),
        dict(name="σt одной ВЧ: трекинг / Хаиссински", value=s["sigma_t"], reference=s["haissinski"],
             rel=abs(s["sigma_t"] / s["haissinski"] - 1), ok=abs(s["sigma_t"] / s["haissinski"] - 1) < stat + 0.02),
        dict(name="σt плоский потенциал: трекинг / Хаиссински", value=f["sigma_t"], reference=f["haissinski"],
             rel=abs(f["sigma_t"] / f["haissinski"] - 1), ok=abs(f["sigma_t"] / f["haissinski"] - 1) < stat + 0.03),
        dict(name="удлинение σt(плоский)/σt(одна ВЧ): трекинг / Хаиссински", value=f["sigma_t"] / s["sigma_t"],
             reference=f["haissinski"] / s["haissinski"],
             rel=abs((f["sigma_t"] / s["sigma_t"]) / (f["haissinski"] / s["haissinski"]) - 1),
             ok=abs((f["sigma_t"] / s["sigma_t"]) / (f["haissinski"] / s["haissinski"]) - 1) < 2 * stat + 0.03)]
    return out


def main():
    r = run()
    print(f"кольцо 3 ГэВ: U₀ = {r['U0']:.4f} МэВ, σδ (интегралы) = {r['sigma_delta0']:.4e}, αc = {r['alphac']:.4f}; "
          f"плоский потенциал n = 3: V_h = {r['flat']['Vh']:.4f} МВ, φ_h = {math.degrees(r['flat']['phih']):.2f}°, "
          f"φ₁ = {math.degrees(r['flat']['phi1']):.2f}°")
    for k, c in r["cases"].items():
        print(f"  {k:6s}: σt = {c['sigma_t']*1e12:7.1f} ± {c['sigma_t_err']*1e12:.1f} пс (Хаиссински {c['haissinski']*1e12:7.1f}), "
              f"σδ = {c['sigma_delta']:.4e}, живых {c['alive']}")
    for c in r["checks"]:
        print(f"  {c['name']}: {c['value']:.4g} против {c['reference']:.4g} ({c['rel']*100:.1f} %) — "
              f"{'совпадает' if c['ok'] else 'РАСХОДИТСЯ'}")


if __name__ == "__main__":
    main()
