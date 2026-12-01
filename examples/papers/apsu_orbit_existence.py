# -*- coding: utf-8 -*-
"""Эталон 4. Существует ли замкнутая орбита у машины с ошибками — в зависимости от масштаба ошибок.
Статья: APS-U, Sajaev 2019 (при номинальных ошибках орбиты нет у 100 % машин, при половинных она есть у ~10 %;
протяжка и гомотопия доводят успех до 95 % из 200 машин); ALS-U, Hellert 2022 — та же кривая. Здесь — СИЛА-26 с
допусками проекта (element_errors.csv: по видам элементов) ×f, ансамбль через synchrotronsim.commissioning:
доля машин с замкнутой орбитой без коррекции и с коррекцией (протяжка + SVD).

Сверка — качественная (решётка и допуски другие): резкий спад доли машин с орбитой в узком диапазоне масштаба
ошибок (почти все → почти никто за множитель ~4), коррекция с протяжкой возвращает часть машин там, где орбиты нет;
наш прежний сценарий co_existence.py (допуски APS-U, опоры) — f = 0,5 → 11 %, f = 1 → 0 %.

    py -3.14 examples/papers/apsu_orbit_existence.py
"""
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
sys.path.insert(0, ROOT)


def tolerances(scale=1.0, path=None):
    """Допуски СИЛА (errors.load_tolerances: по видам; field_pct — %) → формат commissioning ×scale."""
    import errors
    out = {}
    for kind, t in errors.load_tolerances(path).items():
        d = {k: float(v) * scale for k, v in t.items() if k in ("dx", "dy", "dz", "dyaw", "dpitch", "droll")}
        if "field_pct" in t:
            d["field"] = float(t["field_pct"]) / 100.0 * scale
        out[kind] = d
    return out


FAST = dict(scales=(0.5, 4.0), seeds=range(6), correct_scales=())        # быстрый прогон (тесты, run_all --fast)


def run(machine=26, scales=(0.5, 1.0, 2.0, 3.0, 4.0), seeds=range(20), correct_scales=(2.0, 4.0),
        correct_seeds=range(6), nsl=8):
    from synchrotronsim import commissioning as cm
    from synchrotronsim.store import open_store
    m = open_store().machine(machine) if isinstance(machine, int) else machine
    rows = []
    for f in scales:
        res = cm.ensemble(m, tolerances(f), seeds=seeds, correct=False, nsl=nsl)
        rows.append(dict(scale=f, n=len(res), with_orbit=sum(r["ok"] for r in res), corrected=None))
    for f in correct_scales:
        res = cm.ensemble(m, tolerances(f), seeds=correct_seeds, correct=True, nsl=nsl)
        row = next((r for r in rows if r["scale"] == f), None)
        if row is None:
            row = dict(scale=f, n=0, with_orbit=0, corrected=None)
            rows.append(row)
        row["corrected"] = (sum(x["ok"] for x in res), len(res))
    rows.sort(key=lambda r: r["scale"])
    frac = [(r["scale"], r["with_orbit"] / r["n"]) for r in rows if r["n"]]
    lo, hi = frac[0][1], frac[-1][1]
    checks = [dict(name=f"доля с орбитой при ошибках ×{frac[0][0]:g}", value=lo, reference=1.0, rel=1.0 - lo, ok=lo >= 0.9),
              dict(name=f"доля с орбитой при ошибках ×{frac[-1][0]:g}", value=hi, reference=0.0, rel=hi, ok=hi <= 0.1),
              dict(name="доля не растёт с масштабом ошибок", value=float(sum(b[1] > a[1] for a, b in zip(frac, frac[1:]))),
                   reference=0.0, rel=0.0, ok=all(b[1] <= a[1] for a, b in zip(frac, frac[1:])))]
    for r in rows:
        if r["corrected"] and r["n"]:
            c = r["corrected"][0] / r["corrected"][1]
            checks.append(dict(name=f"коррекция (протяжка + SVD) при ×{r['scale']:g}: доля с орбитой против без неё",
                               value=c, reference=r["with_orbit"] / r["n"], rel=0.0, ok=c > r["with_orbit"] / r["n"]))
    return dict(rows=rows, sigma_quad_um=tolerances(1.0).get("quad", {}).get("dx", 0.0) * 1e6, checks=checks)


def main():
    r = run()
    print(f"СИЛА-26, допуски проекта ×f (квадруполь: σ_dx = {r['sigma_quad_um']:g} мкм × f, крен, поле — так же ×f)")
    for x in r["rows"]:
        c = x["corrected"]
        print(f"  ошибки ×{x['scale']:.2f}: орбита есть у {x['with_orbit']}/{x['n']} машин"
              + (f"; с коррекцией (протяжка + SVD) — {c[0]}/{c[1]}" if c else ""))
    for c in r["checks"]:
        print(f"  {c['name']}: {c['value']:.3g} (ожидание {c['reference']:.3g}) — {'да' if c['ok'] else 'НЕТ'}")

if __name__ == "__main__":
    main()
