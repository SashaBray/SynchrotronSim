# -*- coding: utf-8 -*-
"""Эталон 1. Демпфирование ондуляторами: εx и потери U₀ в зависимости от числа закрытых ИД.
Статья: PETRA IV, arXiv:2408.07995 (демпфирующие вигглеры: εx 43 → 20 пм, U₀ 1,3 → 4,0 МэВ) — тот же опыт на СИЛА-26
с её ондуляторами CPMU18 (слабее демпфирующих вигглеров — эффект меньше, метод тот же).

Эталон для сверки — формула потерь энергии в ИД (Wiedemann): ΔU₀ [МэВ] = 1,2654·10⁻³·E²[ГэВ]·∫B²ds [Т²·м];
у модели «жёсткий край» ∫B²ds = Σaᵢ²·B₀²·λu/4 (aᵢ — доли углов полюсов, концевые ≈ 0,49), «открыт» — зазор 20 мм.

    py -3.14 examples/papers/petra4_id_damping.py
"""
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, ROOT)

import numpy as np


FAST = dict(steps=(0, None))                                               # быстрый прогон (тесты, run_all --fast)


def run(lattice=26, steps=(0, 10, 20, None), open_mm=20.0, closed_mm=5.0, nsl=8):
    from synchrotronsim import response as rs, match, lattice as lt
    import undulator_sr as usr
    ring = rs.make_ring(lattice, nsl=nsl)
    und = [g for g, _ in rs.Index(ring).undulators()]                      # und_01 … по ходу пучка
    gap = {g: ring.knob(f"undulator.{g}.gap") for g in und}
    for k in gap.values():
        k.set(open_mm)                                                     # все открыты
    rows = []
    for n in steps:
        n = len(und) if n is None else n
        for g in und[:n]:
            gap[g].set(closed_mm)                                          # n закрытых
        v = match.values(ring, ["rad.ex0", "rad.U0", "rad.I2", "rad.I5", "rad.Jx"])
        rows.append(dict(n=n, ex0_pm=float(v["rad.ex0"][0]) * 1e12, U0_mev=float(v["rad.U0"][0]),
                         I2=float(v["rad.I2"][0]), I5=float(v["rad.I5"][0]), Jx=float(v["rad.Jx"][0])))
    ring.close()
    E = float(ring.design_mev) / 1000.0
    ang, _, _, th = lt.undulator_poles(usr.P.lam_u, usr.P.N, 1.0, 6000.0)
    a2 = float(np.sum((np.asarray(ang) / th) ** 2))                        # Σaᵢ² (2N полюсов, концевые меньше)
    b5, b20 = usr.B0_of_gap(closed_mm), usr.B0_of_gap(open_mm)
    per_id = 1.2654e-3 * E * E * (b5 ** 2 - b20 ** 2) * a2 * usr.P.lam_u / 4.0
    model = (rows[-1]["U0_mev"] - rows[0]["U0_mev"]) / max(1, rows[-1]["n"] - rows[0]["n"])
    a, b = rows[0], rows[-1]                                                # εx ∝ I5 / (Jx·I2) = I5 / (I2 − I4)
    split = dict(U0=b["U0_mev"] / a["U0_mev"], JxI2=(b["Jx"] * b["I2"]) / (a["Jx"] * a["I2"]), I5=b["I5"] / a["I5"])
    checks = [dict(name="ΔU₀ на один ИД, МэВ", value=model, reference=per_id, rel=abs(model / per_id - 1),
                   ok=abs(model / per_id - 1) < 0.01)]
    return dict(rows=rows, n_und=len(und), per_id=per_id, model=model, split=split, checks=checks)


def main():
    r = run()
    print(f"СИЛА-26: {r['n_und']} ондуляторов CPMU18; закрыт 5 мм, открыт 20 мм")
    for x in r["rows"]:
        print(f"  закрыто {x['n']:2d}: εx = {x['ex0_pm']:6.2f} пм, U₀ = {x['U0_mev']:.4f} МэВ, Jx = {x['Jx']:.4f}")
    for c in r["checks"]:
        print(f"  {c['name']}: модель {c['value']:.6f}, формула {c['reference']:.6f} ({c['rel']*100:.2f} %) — "
              f"{'совпадает' if c['ok'] else 'РАСХОДИТСЯ'}")
    q = r["split"]
    print(f"  почему εx падает слабее роста U₀ (×{q['U0']:.3f}): εx ∝ I5/(I2 − I4), а ИД добавляют только в I2 — "
          f"I2 − I4 растёт ×{q['JxI2']:.3f} (Jx {r['rows'][0]['Jx']:.3f} → {r['rows'][-1]['Jx']:.3f}: у решётки с "
          f"градиентными диполями I4 < 0), и возбуждение I5 ×{q['I5']:.3f}; итого εx ×{q['I5'] / q['JxI2']:.4f}")


if __name__ == "__main__":
    main()
