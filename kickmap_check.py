# -*- coding: utf-8 -*-
"""Кик-карты ондуляторов на реш. 26 (инструмент 10 обзора): сверки и замена полюсной модели картами.

    py -3.14 kickmap_check.py            # → workspace/results/kickmap/check.json, html/kickmap.html

Сверки: карта CPMU18 (аналитика Эллома) против численного интеграла Эллома и прямого трекинга (RK4) через
3D-поле; эталон прохода (kickmap.apply) против pyAT IdTablePass с тем же файлом RADIA; элемент ядра (KMAP)
против эталона. Опыт на реш. 26: 38 ИД — полюса жёсткого края (как есть) против кик-карт с тем же ∫B²dz
(B0 = √(2∫B²dz/L)) без спада поля (kx = 0) и со спадом (kx — допущение, ширина полюса не известна): частоты,
ADTS по пооборотным данным, время оборота.
"""
import itertools
import json
import math
import os
import sys
import time

os.environ.setdefault("SS_SECTOR", "1")
import numpy as np

import ring_analysis as ra
import ring_cpp as rc
from synchrotronsim import kickmap as kmp, spectral as sp

OUT = os.path.join("workspace", "results", "kickmap")
E = 6000.0
LAM = 0.018
KX_ROLL = 28.0            # 1/м — допущение: спад поля поперёк ~1 % на ±5 мм (ширина полюса не известна)


def save(d):
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, "check.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(d, f, ensure_ascii=False, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    print(f"  → {p}")


def id_groups(r):
    """Ондуляторы реш. 26: подряд идущие полюса und_UE0/UPM/UPP/UE1 → [индексы магнитов]."""
    devs = [str(m.dev) for m in r.mags]
    idx = [j for j, d in enumerate(devs) if d.split("_")[-1] in ("UPM", "UPP", "UE0", "UE1")]
    return [[j for _, j in g] for _, g in itertools.groupby(enumerate(idx), lambda t: t[1] - t[0])]


def validate():
    out = {}
    B0, N = 1.1, 30
    L = N * LAM
    x = np.linspace(-6e-3, 6e-3, 25); y = np.linspace(-2.5e-3, 2.5e-3, 11)
    ana = kmp.planar_undulator(B0, LAM, L, x, y, kx=KX_ROLL)
    fld = kmp.planar_field(B0, LAM, kx=KX_ROLL)
    num = kmp.from_field(fld, L, x[::4], y[::2], nz=6000)
    out["elleaume_numeric"] = dict(dkx=float(np.max(np.abs(num.kx - ana.kx[::2, ::4])) / np.max(np.abs(ana.kx))),
                                   dky=float(np.max(np.abs(num.ky - ana.ky[::2, ::4])) / np.max(np.abs(ana.ky))))
    b = kmp.brho(E)
    rows = []
    for (x0, y0) in ((0.0, 2e-3), (4e-3, 0.0), (4e-3, 2e-3), (-5e-3, -1.5e-3)):
        s = kmp.track_field(fld, L, x0, y0, E, nz=12000)
        kx_a, ky_a = ana.kick(np.array([x0]), np.array([y0]))
        rows.append(dict(x=x0, y=y0, kx_track=s[1] * b * b, kx_map=float(kx_a[0]), ky_track=s[3] * b * b,
                         ky_map=float(ky_a[0])))
    out["field_tracking"] = rows
    p = os.path.join(OUT, "cpmu18_radia.txt")
    os.makedirs(OUT, exist_ok=True)
    ana.write_radia(p)
    back = kmp.KickMap.read_radia(p)
    out["radia_roundtrip"] = float(max(np.max(np.abs(back.kx - ana.kx)), np.max(np.abs(back.ky - ana.ky))))
    rng = np.random.default_rng(2)
    st = rng.normal(0, [1.5e-3, 1e-5, 8e-4, 1e-5, 0.0, 1e-3], (200, 6))
    try:
        import at
        res = []
        for ns in (1, 5):
            ref = kmp.apply(st, back, E, length=L, nslice=ns)
            lat = at.Lattice([at.InsertionDeviceKickMap("ID", ns, p, E / 1e3)], energy=E * 1e6); lat.disable_6d()
            pa = np.asfortranarray(np.vstack([st[:, 0], st[:, 1], st[:, 2], st[:, 3], st[:, 5], st[:, 4]]))
            o = lat.track(pa.copy(order="F"), nturns=1)[0][:, :, 0, -1]
            res.append(dict(nslice=ns, dmax=float(np.max(np.abs(o[[0, 1, 2, 3], :].T - ref[:, [0, 1, 2, 3]])))))
        out["pyat"] = res
    except ImportError:
        out["pyat"] = None
    # элемент ядра против эталона: Сибирь, элемент без поля
    r = rc.CppRing(lattice=2, start_before_first_m=1.4335, design_mev=3000.0, nsl=8, radiation="off", apertures=None)
    try:
        j = next(i for i, m in enumerate(r.mags) if not m.sector and not m.kick_sector and m.Leff > 0.05 and i > 0)
        Lj = float(r.mags[j].Leff)
        km = kmp.planar_undulator(1.6, 0.04, Lj, np.linspace(-0.02, 0.02, 41), np.linspace(-0.01, 0.01, 21), kx=40.0)
        st2 = rng.normal(0, [2e-3, 1e-4, 1e-3, 1e-4, 1e-3, 1e-3], (8, 6))
        gap = float(r.s_in[j] - r.s_out[j - 1])                                  # стык j−1 → j (дрейф)
        parity = []
        for ns in (1, 3):
            r.set_kickmap(j, km, nslice=ns)
            rows_ = r.track_elements(st2)
            ent = np.column_stack(kmp._drift([rows_[:, j - 1, i] for i in range(6)], gap)) if gap > 0 else rows_[:, j - 1]
            ref = kmp.apply(ent, km, 3000.0, length=Lj, nslice=ns)
            parity.append(dict(nslice=ns, dmax=float(np.max(np.abs(rows_[:, j, :4] - ref[:, :4]))),
                               kick=float(np.max(np.abs(ref[:, [1, 3]] - ent[:, [1, 3]])))))
        r.remove_kickmap(j)
        out["kernel_parity"] = dict(element=j, dev=str(r.mags[j].dev), gap=gap, rows=parity)
    finally:
        r.close()
    print(f"[проверки] численный Эллом {out['elleaume_numeric']}; RADIA {out['radia_roundtrip']:.1e}; pyAT {out['pyat']};"
          f" ядро {out['kernel_parity']['rows']}")
    return out


GRID_COARSE = (np.linspace(-12e-3, 12e-3, 49), np.linspace(-5e-3, 5e-3, 41))      # шаг 0,5 × 0,25 мм
GRID_FINE = (np.linspace(-10e-3, 10e-3, 101), np.linspace(-3e-3, 3e-3, 241))       # шаг 0,2 × 0,025 мм
CASES = (("полюса жёсткого края", dict(mode="poles")),
         ("полюса, грань 2-го порядка", dict(mode="poles", edge_order=2)),
         ("ИД выключены", dict(mode="off")),
         ("ИД выключены, грань 2-го порядка", dict(mode="off", edge_order=2)),
         ("карта kx=0, сетка 0,25 мм", dict(mode="kmap", grid=GRID_COARSE)),
         ("карта kx=0, сетка 0,025 мм", dict(mode="kmap", grid=GRID_FINE)),
         (f"карта kx={KX_ROLL:g} 1/м, сетка 0,025 мм", dict(mode="kmap", grid=GRID_FINE, kx=KX_ROLL)))


def ring26(mode, kx=0.0, grid=GRID_COARSE, edge_order=1):
    """Реш. 26 с ИД: mode='poles' — полюса как есть; 'off' — полюса выключены (BSCALE 0); 'kmap' — полюса
    выключены, кик-карта с тем же ∫B²dz на среднем полюсе каждого ИД."""
    r = rc.CppRing(lattice=26, design_mev=E, nsl=5, radiation="off", apertures=None, edge_order=edge_order)
    if mode == "poles":
        return r, None
    groups = id_groups(r)
    r.set_base([("BSCALE", j, 0.0) for g in groups for j in g])
    if mode == "off":
        return r, None
    b = kmp.brho(E)
    maps, M = [], r.mags
    for g in groups:
        th = np.array([M[j]._bend0[0] for j in g]); Lp = np.array([float(M[j].Leff) for j in g])   # исходный θ0
        L_id = float(r.s_out[g[-1]] - r.s_in[g[0]])
        intB2 = b * b * float(np.sum(th * th / Lp))                             # ∫B²dz полюсов, Т²·м
        maps.append(dict(j=g[len(g) // 2], B0=math.sqrt(2 * intB2 / L_id), L=L_id, intB2=intB2))
    for m in maps:
        r.set_kickmap(m["j"], kmp.planar_undulator(m["B0"], LAM, m["L"], *grid, kx=kx), nslice=1)
    return r, maps


def _adts(r, tw, co, amps):
    beta = (float(tw["betax"][-1]), float(tw["betay"][-1])); alpha = (float(tw["alphax"][-1]), float(tw["alphay"][-1]))
    st = [co + [a * 1e-3, 0, 2e-6, 0, 0, 0] for a in amps] + [co + [2e-6, 0, a * 0.5e-3, 0, 0, 0] for a in amps]
    t1 = time.time()
    T = r.track_tbt(np.array(st), 1024)
    t_trk = time.time() - t1
    rows = []
    for i, tr in enumerate(T):
        q = sp.spectrum(tr[:1024], beta, alpha, orbit=co)
        rows.append(dict(plane="x" if i < len(amps) else "y", Jx=q["Jx"], Jy=q["Jy"], nux=q["nux"], nuy=q["nuy"]))
    fit = {}
    for pl, key in (("x", "Jx"), ("y", "Jy")):
        R = [q for q in rows if q["plane"] == pl]
        J = np.array([q[key] for q in R])
        for nu in ("nux", "nuy"):
            fit[f"d{nu}/dJ{pl}"] = float(np.polyfit(J, [q[nu] for q in R], 2)[1])
    return fit, rows, t_trk


def study():
    out = {}
    amps = [0.2, 0.4, 0.6, 0.8]                                                   # мм: x; по y — вдвое меньше
    tws = {}
    for name, kw in CASES:
        t0 = time.time()
        r, maps = ring26(**kw)
        try:
            tw = ra.twiss(r)
            co = np.asarray(ra.closed_orbit(r), float)
            fit, rows, t_trk = _adts(r, tw, co, amps)
            ch = ra.chromaticity(r, deltas=np.linspace(-1e-3, 1e-3, 5), order=1)
            tws[name] = tw
            out[name] = dict(nu=[float(tw["nux"]), float(tw["nuy"])], xi=[float(ch["xi_x"][1]), float(ch["xi_y"][1])],
                             adts=fit, tbt=rows, ms_per_turn=t_trk / 1024 * 1e3, maps=maps, seconds=time.time() - t0)
            if name != CASES[0][0]:
                ref = tws[CASES[0][0]]
                out[name]["beat_vs_poles"] = [float(np.max(np.abs(tw[f"beta{p}"] / ref[f"beta{p}"] - 1))) for p in "xy"]
            print(f"[{name}] ν {tw['nux']:.6f} {tw['nuy']:.6f}  ξ {ch['xi_x'][1]:+.4f} {ch['xi_y'][1]:+.4f}  "
                  f"ADTS {', '.join(f'{k} {v:.0f}' for k, v in fit.items())}  {t_trk / 1024 * 1e3:.2f} мс/оборот")
        finally:
            r.close()
    # оценка «на пальцах» по β в центрах ИД (кольцо без ИД): линейный сдвиг, прямой хроматизм, ADTS от ch(ky·y)
    r, _ = ring26("off")
    try:
        mid = [g[len(g) // 2] for g in id_groups(r)]
    finally:
        r.close()
    by = np.array([float(tws["ИД выключены"]["betay"][j]) for j in mid])
    mp = next(v["maps"] for v in out.values() if v.get("maps"))
    b = kmp.brho(E); k = 2 * math.pi / LAM
    f = np.array([m["intB2"] for m in mp]) / b ** 2                               # ∫B²dz/(Bρ)², 1/м
    c = f * (2.0 / 3.0) * k * k                                                    # Δy′ = −f·(y + (2/3)k²y³)
    out["estimate"] = dict(betay_id=by.tolist(), dnuy=float(np.sum(by * f) / (4 * math.pi)),
                           dxiy_direct=float(-2 * np.sum(by * f) / (4 * math.pi)),
                           dnuy_dJy_intrinsic=float(3 * np.sum(c * by * by) / (8 * math.pi)))
    print(f"[оценка] Δνy {out['estimate']['dnuy']:.5f}; прямой Δξy {out['estimate']['dxiy_direct']:+.4f}; "
          f"собственный dνy/dJy от ch(ky·y) {out['estimate']['dnuy_dJy_intrinsic']:+.0f}; βy в ИД {by.min():.2f}…{by.max():.2f} м")
    return out


def main():
    sys.stdout.reconfigure(encoding="utf-8", line_buffering=True)
    res = dict(validate=validate(), study=study())
    save(res)


if __name__ == "__main__":
    main()
