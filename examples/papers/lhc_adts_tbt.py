# -*- coding: utf-8 -*-
"""Эталон 3. Сдвиг частоты с амплитудой (ADTS) по пооборотным данным BPM.
Статья: LHC, PRAB 26, 121001 (2023) — удар, пооборотные показания с шумом, NAFF, наклон ν(2J), сравнение с моделью
(первая операционная коррекция по ADTS). Здесь — синтетический замер на решётке (СИЛА-26 по умолчанию): удар по x на
нескольких амплитудах, показания одного BPM с шумом σ_BPM, NAFF по нормированной комплексной координате, линейная
подгонка ν(J); эталон — нормальная форма отображения оборота (ring_map, те же срезы, что у трекинга).

    py -3.14 examples/papers/lhc_adts_tbt.py
"""
import math
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, ROOT)

import numpy as np


FAST = dict(nsl=4, amps_mm=(0.4, 0.8, 1.2), turns=512, tol=0.05)          # быстрый прогон (тесты, run_all --fast)


def run(machine=26, nsl=40, amps_mm=(0.25, 0.5, 0.75, 1.0, 1.25), turns=1024, bpm_noise=1e-6, seed=1, tol=0.03):
    from synchrotronsim import response as rs
    import ring_analysis as ra
    import ring_map as rmap
    ring = rs.make_ring(machine, nsl=nsl)
    try:
        nf = rmap.normal_form(ring, 4, slices="ring")                 # модель: те же срезы, что трекинг
        tw, co = ra.twiss(ring), ra.closed_orbit(ring)
        bpm = [j for j, k in enumerate(ring.kinds) if k == "monitor"][0]
        bx, ax = float(tw["betax"][bpm]), float(tw["alphax"][bpm])
        o = ring.track_elements([co])[0][bpm]
        Z = np.tile(co, (len(amps_mm), 1))
        Z[:, 0] += np.asarray(amps_mm) * 1e-3                         # «удар» — начальное смещение у плоскости
        Z[:, 2] += 1e-6
        T = ring.track_bpm(Z, turns, [bpm])[:, :, 0, :]
    finally:
        ring.close()
    g = np.random.default_rng(seed)
    nus, Js = [], []
    for p in range(len(amps_mm)):
        x = T[p, :, 0] - o[0] + g.normal(0.0, bpm_noise, turns)      # показания BPM с шумом
        px = T[p, :, 1] - o[1]
        z = (x - 1j * (ax * x + bx * px)) / math.sqrt(bx)
        nus.append(float(np.ravel(ra.naff(z, 1)[0])[0]))
        Js.append(float(np.mean((x ** 2 + (ax * x + bx * px) ** 2) / (2.0 * bx))))
    slope, nu0 = np.polyfit(Js, nus, 1)
    ref = float(nf["dnux/dJx"])
    rel = abs(slope / ref - 1)
    return dict(amps_mm=list(amps_mm), J=Js, nu=nus, slope=float(slope), nu0=float(nu0), nf=nf,
                checks=[dict(name="dνx/dJx, 1/м: замер / нормальная форма", value=float(slope), reference=ref, rel=rel,
                             ok=rel < tol),
                        dict(name="νx(J→0): замер / нормальная форма (дробная)", value=float(nu0) % 1.0,
                             reference=float(nf["nux"]) % 1.0, rel=abs(float(nu0) % 1.0 - float(nf["nux"]) % 1.0),
                             ok=abs(float(nu0) % 1.0 - float(nf["nux"]) % 1.0) < 1e-4)])


def main():
    r = run()
    for a, J, nu in zip(r["amps_mm"], r["J"], r["nu"]):
        print(f"  удар {a:.2f} мм: 2J = {2*J*1e9:8.3f} нм, νx = {nu:.6f}")
    for c in r["checks"]:
        print(f"  {c['name']}: {c['value']:.6g} против {c['reference']:.6g} ({c['rel']*100:.2f} %) — "
              f"{'совпадает' if c['ok'] else 'РАСХОДИТСЯ'}")


if __name__ == "__main__":
    main()
