# -*- coding: utf-8 -*-
"""Все эталоны по статьям подряд: сводная таблица «величина — SynchrotronSim — эталон — расхождение — итог».

    py -3.14 examples/papers/run_all.py            полный прогон (~10 мин)
    py -3.14 examples/papers/run_all.py --fast     быстрые параметры (FAST каждого сценария, ~2 мин)
    py -3.14 examples/papers/run_all.py --csv out.csv   ещё и таблица в CSV («;», десятичная запятая — для Excel)
"""
import argparse
import importlib.util
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
BENCHMARKS = ("petra4_id_damping", "double_rf_flat_potential", "lhc_adts_tbt", "apsu_orbit_existence")


def load(name):
    """Модуль сценария по имени (папка examples/papers не пакет)."""
    spec = importlib.util.spec_from_file_location(f"papers_{name}", os.path.join(HERE, name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def run_all(names=BENCHMARKS, fast=False, progress=print):
    rows = []
    for n in names:
        mod = load(n)
        t = time.time()
        r = mod.run(**(getattr(mod, "FAST", {}) if fast else {}))
        dt = time.time() - t
        for c in r["checks"]:
            rows.append(dict(benchmark=n, seconds=dt, **{k: c[k] for k in ("name", "value", "reference", "rel", "ok")}))
        if progress:
            progress(f"{n}: {sum(c['ok'] for c in r['checks'])}/{len(r['checks'])} проверок, {dt:.0f} с")
    return rows


def write_csv(rows, path):
    def num(v):
        return f"{v:.6g}".replace(".", ",") if isinstance(v, float) else str(v)
    with open(path, "w", encoding="utf-8-sig") as f:
        f.write("эталон;величина;SynchrotronSim;эталон_значение;расхождение_отн;итог;время_с\n")
        for r in rows:
            f.write(";".join([r["benchmark"], r["name"], num(float(r["value"])), num(float(r["reference"])),
                              num(float(r["rel"])), "да" if r["ok"] else "нет", num(float(r["seconds"]))]) + "\n")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--fast", action="store_true", help="быстрые параметры каждого сценария (FAST)")
    ap.add_argument("--only", nargs="*", choices=BENCHMARKS, help="только эти сценарии")
    ap.add_argument("--csv", help="записать сводку в CSV")
    a = ap.parse_args(argv)
    rows = run_all(a.only or BENCHMARKS, fast=a.fast)
    print()
    for r in rows:
        print(f"{'✓' if r['ok'] else '✗'} {r['benchmark']:26s} {r['name']}: {r['value']:.5g} / {r['reference']:.5g}"
              f" ({r['rel'] * 100:.2f} %)")
    if a.csv:
        write_csv(rows, a.csv)
        print("CSV:", a.csv)
    return 0 if all(r["ok"] for r in rows) else 1


if __name__ == "__main__":
    sys.exit(main())
