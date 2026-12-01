# -*- coding: utf-8 -*-
"""Самопроверка установки SynchrotronSim (Linux, Google Colab, Windows):

    python -m synchrotronsim.selfcheck                  # ядро без данных: линия FODO против матриц толстых линз
    python -m synchrotronsim.selfcheck sila26.ssmachine # + кольцо из документа машины: оптика и матрицы отклика

Без данных проверяет, что модуль расширения synchrotronsim._engine загружается и считает: короткая линия
QF — дрейф — QD — дрейф — датчик собирается прямо из описания (без машины и таблиц), частица малой амплитуды
сравнивается с произведением матриц толстых линз и дрейфов (отличие — только нелинейность и срезы интегратора),
пакет частиц OpenMP — с теми же частицами по одной (бит-в-бит). С документом (synchrotronsim.documents.save_machine)
— кольцо ring_cpp.CppRing, частоты и замкнутая орбита, отклик орбиты на кики (аналитика против разностей) и
частот на семейство квадруполей. Код возврата 0 — всё в порядке.
"""
from __future__ import annotations

import math
import os
import platform
import sys
import time

import numpy as np


def _drift(L):
    return np.array([[1.0, L], [0.0, 1.0]])


def _quad(k, L):
    if k > 0:
        w = math.sqrt(k)
        return np.array([[math.cos(w * L), math.sin(w * L) / w], [-w * math.sin(w * L), math.cos(w * L)]])
    w = math.sqrt(-k)
    return np.array([[math.cosh(w * L), math.sinh(w * L) / w], [w * math.sinh(w * L), math.cosh(w * L)]])


def fodo_line(nsl=40, design_mev=6000.0, k1=0.5):
    """Линия плоскость — 0,5 м — QF (0,3 м) — 1 м — QD (0,3 м) — 1 м — датчик прямо в ядре: (кольцо ядра, параметры).
    Сила в описании — «поле» в единицах БД: ядро собирает k1 = QP·G (QP = matrix_tracker.QP, суррогатная энергия)."""
    from synchrotronsim import _engine
    import matrix_tracker as mt
    Lq, gap, lead = 0.3, 1.0, 0.5
    G = k1 / float(mt.QP)
    xc = [lead + Lq / 2, lead + Lq + gap + Lq / 2, lead + 2 * Lq + 2 * gap]
    n = 3
    f = lambda v: np.ascontiguousarray(np.asarray(v, float))
    z = f(np.zeros(n))
    spec = {"dev": ["QF", "QD", "BPM"], "kind": ["quad", "quad", "monitor"], "x": f(xc), "y": z, "z": z, "yaw": z,
            "pitch": z, "roll": z, "leff": f([Lq, Lq, 0.0]), "B": z, "G": f([G, -G, 0.0]),
            "Gv": f([G, -G, 0.0]), "S": z, "O": z, "e1": z, "e2": z, "lf1": z, "lf2": z, "nsl_box": [40, 40, 40]}
    r = _engine.Ring(spec=spec, cavities=[], lattice=0, lead=lead, design_mev=design_mev, sr=False, isr=False,
                     nsl=nsl, order=4, rf=False, volt_mv=0.0, harmonic=0.0, phase_deg=0.0, seed=1, nsl_dev={},
                     nsl_dev_explicit=True)
    return r, dict(Lq=Lq, gap=gap, lead=lead, k1=k1)


def check_engine(verbose=True):
    """Ядро без данных. Возврат dict итогов; AssertionError — расхождение."""
    from synchrotronsim import _engine
    import ring_cpp
    out = {"omp_threads": int(_engine.omp_threads())}
    r, g = fodo_line()
    D = ring_cpp.parse_describe(r.describe_flat(), 3)
    k1f, k1d = float(D["k1"][0]), float(D["k1"][1])
    assert abs(k1f - g["k1"]) < 1e-12 and abs(k1d + g["k1"]) < 1e-12, f"k1 QF/QD {k1f}/{k1d} против ±{g['k1']}"
    Lq, gap, lead = g["Lq"], g["gap"], g["lead"]
    Mx = [_quad(k1f, Lq) @ _drift(lead)]
    Mx.append(_quad(k1d, Lq) @ _drift(gap) @ Mx[0])
    Mx.append(_drift(gap) @ Mx[1])
    My = [_quad(-k1f, Lq) @ _drift(lead)]
    My.append(_quad(-k1d, Lq) @ _drift(gap) @ My[0])
    My.append(_drift(gap) @ My[1])
    a = 1e-6
    st = np.array([[a, 0.3 * a, -0.5 * a, 0.2 * a, 0.0, 0.0]])
    T = np.asarray(r.track_elements(st, 0))[0]
    err = 0.0
    for j in range(3):
        ex = Mx[j] @ st[0, :2]
        ey = My[j] @ st[0, 2:4]
        err = max(err, float(np.max(np.abs(T[j, :2] - ex))), float(np.max(np.abs(T[j, 2:4] - ey))))
    out["fodo_vs_matrices"] = err / a
    assert err / a < 1e-6, f"линия FODO против матриц: {err / a:.2e} (отн.)"
    rng = np.random.default_rng(1)
    S = np.ascontiguousarray(rng.normal(0, 1e-4, (2000, 6)))
    S[:, 4] = 0.0
    S[:, 5] *= 10.0
    TS = np.asarray(r.track_elements(S, 0))
    one = np.stack([np.asarray(r.track_elements(np.ascontiguousarray(S[i:i + 1]), 0))[0] for i in (0, 777, 1999)])
    same = bool(np.array_equal(TS[[0, 777, 1999]], one))
    out["openmp_bitwise"] = same
    assert same, "пакет OpenMP и частица по одной разошлись"
    if verbose:
        print(f"ядро: потоков OpenMP {out['omp_threads']}; линия FODO против матриц толстых линз "
              f"{out['fodo_vs_matrices']:.1e} (отн.); пакет 2000 частиц ≡ по одной: {same}")
    return out


def check_machine(path, verbose=True):
    """Кольцо из документа машины: частоты, орбита, отклики. Возврат dict итогов."""
    from synchrotronsim.documents import load_machine
    from synchrotronsim import response as rs
    import ring_analysis as ra
    t0 = time.time()
    m = load_machine(path)
    ring = rs.make_ring(m)
    t1 = time.time()
    tw = ra.twiss(ring)
    co = ra.closed_orbit(ring)
    t2 = time.time()
    out = dict(lattice=int(m.lattice_id), n_mag=int(ring.n_mag), circumference=float(ring.circumference),
               nux=float(tw["nux"]), nuy=float(tw["nuy"]), co_max=float(np.max(np.abs(co[:4]))),
               t_build=t1 - t0, t_twiss=t2 - t1)
    kick = [j for j, k in enumerate(ring.kinds) if k == "kicker"][:4]
    if kick:
        knobs = [f"element.#{j}.hkick" for j in kick]
        Ra = rs.response(ring, knobs, ["obs.ebpm.x"], method="analytic")
        R4 = rs.response(ring, knobs, ["obs.ebpm.x"], method="fd4", step=1e-5)
        out["orm_fd4_vs_analytic"] = float(np.max(np.abs(R4.matrix - Ra.matrix)) / np.max(np.abs(Ra.matrix)))
        out["t_orm"] = R4.info["seconds"]
        assert out["orm_fd4_vs_analytic"] < 1e-5, f"отклик орбиты: разности против аналитики {out['orm_fd4_vs_analytic']:.1e}"
    quads = [d for d, k in zip(rs.Index(ring).devs, ring.kinds) if k == "quad"]
    if quads:
        Rq = rs.response(ring, [f"element.{quads[0]}.k1"], ["optics.nux", "optics.nuy"])
        out["dnu_dk1"] = Rq.matrix[:, 0].tolist()
        out["t_tunes"] = Rq.info["seconds"]
    if verbose:
        print(f"машина {out['lattice']}: {out['n_mag']} элементов, периметр {out['circumference']:.3f} м; "
              f"ν = {out['nux']:.5f} / {out['nuy']:.5f}; сборка {out['t_build']:.1f} с, оптика {out['t_twiss']:.1f} с")
        if "orm_fd4_vs_analytic" in out:
            print(f"отклик орбиты на 4 кика: 4-й порядок против аналитики {out['orm_fd4_vs_analytic']:.1e} "
                  f"({out['t_orm']:.1f} с)")
        if "dnu_dk1" in out:
            print(f"∂ν/∂k1 семейства {quads[0]}: {out['dnu_dk1'][0]:.4f} / {out['dnu_dk1'][1]:.4f} ({out['t_tunes']:.1f} с)")
    return out


def main(argv=None):
    argv = sys.argv[1:] if argv is None else list(argv)
    print(f"SynchrotronSim, самопроверка: Python {platform.python_version()} ({platform.system()} "
          f"{platform.machine()}), numpy {np.__version__}")
    try:
        import synchrotronsim
        if not synchrotronsim.ENGINE_AVAILABLE:
            print(f"ОШИБКА: модуль расширения не загружается: {synchrotronsim.ENGINE_ERROR}")
            return 2
        print(f"модуль расширения: {os.path.basename(synchrotronsim._engine.__file__)}")
        check_engine()
        for p in argv:
            check_machine(p)
    except AssertionError as e:
        print(f"ОШИБКА: {e}")
        return 1
    print("всё в порядке")
    return 0


if __name__ == "__main__":
    sys.exit(main())
