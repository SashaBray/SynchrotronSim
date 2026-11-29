# -*- coding: utf-8 -*-
"""Третий эталон: SynchrotronSim против pyAT (Accelerator Toolbox) и MAD-X (cpymad) на одной решётке, переданной
через synchrotronsim.exchange (инструмент 9 обзора).

    py -3.14 exchange_check.py                    # Сибирь и реш. 26 → workspace/results/exchange/*.json
    py -3.14 exchange_check.py --machine 26
    py -3.14 exchange_report.py                   # → workspace/results/html/exchange.html

Что сравнивается:
  оптика — частоты и хроматичность при 8 и 40 срезах/шагах (ядро, pyAT обычный и точный) и MAD-X (точные матрицы),
           β по элементам против MAD-X; матрица изгиба вне импульса (член края второго порядка);
  радиационные параметры — U0, Jx, εx0, σδ0, τ (ядро: ring_matrix.radiation_integrals; pyAT: radiation_parameters;
           MAD-X: интегралы synch_1…5 сводки twiss);
  ADTS — нормальная форма ядра (точные тела) против трекинга pyAT (at.detuning, 40 шагов);
  трекинг — 1 и 100 оборотов против pyAT при одинаковом числе шагов;
  openPMD — запись и чтение пучка (круг до точности double).
"""
import argparse
import json
import math
import os
import sys
import time

os.environ.setdefault("SS_SECTOR", "1")
import numpy as np

import ring_analysis as ra
import ring_cpp as rc
from synchrotronsim import exchange as xc

OUT = os.path.join("workspace", "results", "exchange")


def save(name, d):
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, f"{name}.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(d, f, ensure_ascii=False, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    print(f"  → {p}")


def ring_of(machine, nsl, edge_order=1):
    if machine == "sib":
        return rc.CppRing(lattice=2, start_before_first_m=1.4335, design_mev=3000.0, nsl=nsl, radiation="off",
                          apertures=None, edge_order=edge_order)
    return rc.CppRing(lattice=26, design_mev=6000.0, nsl=nsl, radiation="off", apertures=None, edge_order=edge_order)


def _pyat_optics(lat):
    import at
    lat.disable_6d()
    _, rd, _ = at.linopt6(lat, get_chrom=True)
    return [float(v) for v in rd.tune], [float(v) for v in rd.chromaticity]


def optics(machine):
    import at
    out = dict(machine=machine, ss={}, ss_e2={}, pyat={}, pyat_exact={})
    deltas = np.linspace(-2e-3, 2e-3, 9)
    for nsl in (8, 40):
        r = ring_of(machine, nsl)
        try:
            tw = ra.twiss(r)
            ch = ra.chromaticity(r, deltas=deltas, order=2)
            out["ss"][nsl] = dict(nu=[float(tw["nux"]), float(tw["nuy"])], xi=[float(ch["xi_x"][1]), float(ch["xi_y"][1])])
            ip = [int(float(tw["nux"])), int(float(tw["nuy"]))]
            for key, exact in (("pyat", False), ("pyat_exact", True)):
                nu, xi = _pyat_optics(xc.to_pyat(r, exact=exact, nsl=nsl))
                out[key][nsl] = dict(nu=[ip[0] + nu[0], ip[1] + nu[1]], xi=xi)
            if nsl == 40:                                   # ядро с гранью 2-го порядка (elegant EDGE_ORDER=2)
                r2 = ring_of(machine, 40, edge_order=2)
                try:
                    tw2 = ra.twiss(r2); ch2 = ra.chromaticity(r2, deltas=deltas, order=2)
                    out["ss_e2"][nsl] = dict(nu=[float(tw2["nux"]), float(tw2["nuy"])],
                                             xi=[float(ch2["xi_x"][1]), float(ch2["xi_y"][1])])
                finally:
                    r2.close()
            if nsl == 40:
                els = xc.element_list(r)
                m = xc.madx(r)
                tws = m.twiss(sequence="SSRING", chrom=True)
                s = m.table.summ
                out["madx"] = dict(nu=[float(s.q1[0]), float(s.q2[0])], xi=[float(s.dq1[0]), float(s.dq2[0])])
                idx = {n.split(":")[0].upper(): i for i, n in enumerate(tws.name)}
                pairs = [(idx[e["name"].upper()], e["j"]) for e in els if e.get("j") is not None and e["name"].upper() in idx]
                im = np.array([a for a, _ in pairs]); js = np.array([b for _, b in pairs])
                bx_m, by_m = np.array(tws.betx)[im], np.array(tws.bety)[im]
                s_el = np.asarray(r.s_out, float)[js]
                out["beta_vs_madx"] = dict(s=s_el.tolist(), dbx=(tw["betax"][js] / bx_m - 1).tolist(),
                                           dby=(tw["betay"][js] / by_m - 1).tolist(),
                                           dx_m=(np.asarray(tw["etax"])[js] - np.array(tws.dx)[im]).tolist())
                synch = {}
                for k in ("synch_1", "synch_2", "synch_3", "synch_4", "synch_5"):
                    try:
                        synch[k] = float(getattr(s, k)[0])
                    except Exception:                                        # noqa: BLE001
                        pass
                out["madx_synch"] = synch
                m.exit()
                out["bend_matrix"] = bend_matrix(r, els)
        finally:
            r.close()
    for k in ("ss", "ss_e2", "pyat", "pyat_exact"):
        for nsl, v in out[k].items():
            print(f"[{machine}] {k:10s} nsl {nsl}: ν {v['nu'][0]:.6f} {v['nu'][1]:.6f}  ξ {v['xi'][0]:+.4f} {v['xi'][1]:+.4f}")
    v = out["madx"]
    print(f"[{machine}] MAD-X          : ν {v['nu'][0]:.6f} {v['nu'][1]:.6f}  ξ {v['xi'][0]:+.4f} {v['xi'][1]:+.4f}")
    b = out["beta_vs_madx"]
    print(f"[{machine}] β ядра (40) / MAD-X − 1: x ≤ {np.max(np.abs(b['dbx'])):.1e}, y ≤ {np.max(np.abs(b['dby'])):.1e}")
    return out


def bend_matrix(r, els, d=1e-3):
    """Вертикальный блок матрицы первого изгиба при δ = ±d: ядро против pyAT (обычный, точный) — член края
    второго порядка (угол траектории к грани x′ при δ ≠ 0) у MAD-X/pyAT точного есть, у ядра (как elegant
    EDGE_ORDER=1) нет."""
    import at
    pos = {e["j"]: i for i, e in enumerate(els) if e.get("j") is not None}
    jb = next(j for j, m in enumerate(r.mags) if m.sector and j > 0)
    P = np.zeros((6, 6)); P[0, 0] = P[1, 1] = P[2, 2] = P[3, 3] = 1; P[4, 5] = 1; P[5, 4] = 1
    res = dict(j=jb, dev=str(r.mags[jb].dev), L=float(r.mags[jb].Leff), rows=[])
    lats = {"pyAT обычный": xc.to_pyat(r, exact=False), "pyAT точный": xc.to_pyat(r, exact=True)}
    for dd in (d, -d):
        co = np.asarray(ra.closed_orbit(r, delta=dd), float)
        _, R, orb = ra.transfer_matrices(r, delta=dd, orbit=co)
        Mss = R[jb] @ np.linalg.inv(R[jb - 1])
        z_in = orb[jb - 1]
        z = np.array([z_in[0], z_in[1], z_in[2], z_in[3], z_in[5], z_in[4]])
        row = dict(delta=dd, xp_entry=float(z_in[1]), ss_R43=float(Mss[3, 2]))
        for tag, lat in lats.items():
            sub = at.Lattice(lat[pos[jb - 1] + 1: pos[jb] + 1], energy=lat.energy, periodicity=1)
            sub.disable_6d()
            m66, _ = at.find_m66(sub, orbit=z)
            row[tag] = float((P @ m66 @ P.T)[3, 2])
        res["rows"].append(row)
    return res


def radiation(machine):
    import at
    import ring_matrix as rm
    r = ring_of(machine, 40)
    try:
        ri = rm.radiation_integrals(r)
        lat = xc.to_pyat(r, exact=False, nsl=40)
        lat.disable_6d()
        p = lat.radiation_parameters()
        out = dict(machine=machine,
                   ss=dict(U0_mev=ri["U0"], Jx=ri["Jx"], ex0=ri["ex0"], sp0=ri["Sdelta0"], taux=ri["taux"],
                           taup=ri["taudelta"], alphac=ri["alphac"], I2=ri["I2"], I4=ri["I4"], I5=ri["I5"]),
                   pyat=dict(U0_mev=float(p.U0) * 1e-6, Jx=float(p.J[0]), ex0=float(p.emittances[0]),
                             sp0=float(p.sigma_e), taux=float(p.Tau[0]), taup=float(p.Tau[2]),
                             alphac=float(p.alphac), I2=float(p.i2), I4=float(p.i4), I5=float(p.i5)))
    finally:
        r.close()
    for k in ("U0_mev", "Jx", "ex0", "sp0", "taux", "alphac", "I2", "I4", "I5"):
        a, b = out["ss"][k], out["pyat"][k]
        print(f"[{machine}] {k:7s}: ядро {a:.6g}  pyAT {b:.6g}  ({(a / b - 1) * 100:+.3f} %)")
    return out


def adts(machine="26"):
    import at
    import ring_map as rmap
    r = ring_of(machine, 40)
    try:
        nf = rmap.normal_form(r, 4)
        lat = xc.to_pyat(r, exact=False, nsl=40)
        lat.disable_6d()
        t0 = time.time()
        det = at.detuning(lat, xm=2e-4, ym=1e-4, npoints=4, nturns=1024)
        q1 = np.asarray(det[1], float)            # [[dQx/dJx, dQy/dJx], [dQx/dJy, dQy/dJy]]
        pa = {"dnux/dJx": q1[0, 0], "dnuy/dJx": q1[0, 1], "dnux/dJy": q1[1, 0], "dnuy/dJy": q1[1, 1]}
        out = dict(machine=machine, nf={k: float(v) for k, v in nf.items()}, pyat={k: float(v) for k, v in pa.items()},
                   seconds=time.time() - t0)
    finally:
        r.close()
    for k in ("dnux/dJx", "dnuy/dJx", "dnux/dJy", "dnuy/dJy"):
        a, b = out["nf"][k], out["pyat"][k]
        print(f"[{machine}] ADTS {k}: НФ ядра {a:+.4g}  pyAT {b:+.4g}  (отношение {b / a:.4f})")
    return out


def tracking(machine):
    r = ring_of(machine, 8)
    try:
        co = np.asarray(ra.closed_orbit(r), float)
        st = np.array([co + [1e-4, 0, 5e-5, 0, 0, 0], co + [5e-4, 0, 2e-4, 0, 0, 1e-3]])
        pa = np.vstack([st[:, 0], st[:, 1], st[:, 2], st[:, 3], st[:, 5], st[:, 4]])
        out = dict(machine=machine, rows=[])
        for exact in (True, False):
            lat = xc.to_pyat(r, exact=exact)
            lat.disable_6d()
            for nt in (1, 100):
                a = lat.track(pa.copy(order="F"), nturns=nt)[0][:, :, 0, -1]
                b = r.track(st, nt)
                d = np.max(np.abs(a[[0, 1, 2, 3], :].T - b[:, [0, 1, 2, 3]]), axis=0)
                out["rows"].append(dict(exact=exact, turns=nt, dmax=d.tolist()))
                print(f"[{machine}] трекинг pyAT {'точный' if exact else 'обычный'} {nt} об.: max|Δ| {np.round(d, 9)}")
    finally:
        r.close()
    return out


def openpmd():
    import tempfile
    from synchrotronsim import beam as bm
    r = ring_of("26", 8)
    try:
        M = np.eye(6)
        rng = np.random.default_rng(1)
        st = rng.normal(0, [1e-5, 1e-6, 2e-6, 2e-7, 3e-3, 1e-3], (1000, 6))
    finally:
        r.close()
    p = os.path.join(tempfile.mkdtemp(), "beam.h5")
    xc.write_openpmd(p, st, 6000.0, charge_c=0.57e-9, s=12.3)
    back, meta = xc.read_openpmd(p)
    err = float(np.max(np.abs(back - st)))
    print(f"[openPMD] круг: max|Δ| {err:.1e}; заряд {meta['totalCharge']:.3e} Кл, частиц {meta['numParticles']}")
    return dict(roundtrip_max=err, total_charge=float(meta["totalCharge"]), n=int(meta["numParticles"]))


def main():
    sys.stdout.reconfigure(encoding="utf-8", line_buffering=True)
    ap = argparse.ArgumentParser(description="Третий эталон: SynchrotronSim против pyAT и MAD-X")
    ap.add_argument("--machine", default="sib,26")
    ap.add_argument("--exp", default="optics,radiation,tracking,adts,openpmd")
    a = ap.parse_args()
    exps = a.exp.split(",")
    for mach in a.machine.split(","):
        res = {}
        for e in exps:
            t0 = time.time()
            if e == "optics":
                res["optics"] = optics(mach)
            elif e == "radiation":
                res["radiation"] = radiation(mach)
            elif e == "tracking":
                res["tracking"] = tracking(mach)
            elif e == "adts" and mach == "26":
                res["adts"] = adts(mach)
            elif e == "openpmd" and mach == "26":
                res["openpmd"] = openpmd()
            print(f"  {e}: {time.time() - t0:.0f} с")
        save(f"check_{mach}", res)


if __name__ == "__main__":
    main()
