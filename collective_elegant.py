# -*- coding: utf-8 -*-
"""Независимая сверка коллективного трекера (synchrotronsim.collective) с elegant на одной и той же сосредоточенной
карте СИЛА-26: ILMATRIX (ν, ξ1, αc, β в точке) + SREFFECTS (затухание и квантовый шум по τ и равновесию) + RFCA
(8 МВ, h = 1296) + широкополосные ZLONGIT / ZTRANSVERSE (Q = 1). ADTS и ξ2 выключены у обоих (у ILMATRIX ADTS —
по амплитуде, не по действию; сверяем коллективную часть).

    py -3.14 collective_check.py elegant
Опыты: (1) удлинение сгустка и сдвиг фазы по току (продольный BBR |Z/n| = 0,3 Ом); (2) вертикальный рост
одиночного сгустка по току при ξ = 0 (поперечный BBR) — порог TMCI. Итог — workspace/results/collective/elegant.json.
"""
import math
import os
import time

import numpy as np

import collective_check as cc
import elegant_diag as ed
from synchrotronsim import collective as co
from synchrotronsim import impedance as im


def _lumped(lr):
    """Карта для сверки: α = 0, без ADTS и ξ2 (у ILMATRIX иное определение амплитуды), ξ1 = 0 по запросу."""
    return co.LumpedRing(**{**lr.__dict__, "alphax": 0.0, "alphay": 0.0, "axx": 0.0, "axy": 0.0, "ayy": 0.0,
                            "xi_x": (0.0,), "xi_y": (0.0,), "alphac2": 0.0})


def _lattice(lr, Q, zl=None, zt=None, dt=0.5e-12, nb=1200, tag="c"):
    E = lr.E
    Jx = 2 * E * lr.T0 / (lr.tau_x * lr.U0)
    Jy = 2 * E * lr.T0 / (lr.tau_y * lr.U0)
    Jd = 2 * E * lr.T0 / (lr.tau_z * lr.U0)
    V, n, ph = lr.rf[0]
    f_rf = lr.h / lr.T0
    beta0 = math.sqrt(1 - 1 / lr.gamma ** 2)
    defs = [f"Q: CHARGE, TOTAL={Q:.12g}",
            f'W: WATCH, FILENAME="{tag}.w", MODE="parameter"',
            f"IL: ILMATRIX, L={lr.C:.12g}, NUX={lr.nux:.12g}, NUY={lr.nuy:.12g}, NUX1M={lr.xi_x[0]:.12g}, "
            f"NUY1M={lr.xi_y[0]:.12g}, BETAX={lr.betax:.12g}, BETAY={lr.betay:.12g}, ALPHAC={lr.alphac:.12g}",
            f"SR: SREFFECTS, JX={Jx:.12g}, JY={Jy:.12g}, JDELTA={Jd:.12g}, EXREF={lr.eps_x:.12g}, "
            f"EYREF={lr.eps_y:.12g}, SDELTAREF={lr.sigma_delta:.12g}, DDELTAREF={-lr.U0 / E:.12g}, "
            f"PREF={math.sqrt((E / (ed.ME_ELEGANT_MEV * 1e6)) ** 2 - 1):.15g}, QEXCITATION=1",
            f"RF: RFCA, L=0, VOLT={V:.12g}, PHASE={math.degrees(ph):.12g}, FREQ={f_rf * beta0:.15g}"]
    line = ["Q", "W", "IL", "SR", "RF"]
    if zl is not None:
        defs.append(f"ZL: ZLONGIT, BROAD_BAND=1, RS={zl.Rs:.12g}, Q={zl.Q:.12g}, FREQ={zl.fr:.12g}, "
                    f"BIN_SIZE={dt:.6g}, N_BINS={nb}")
        line.append("ZL")
    if zt is not None:
        defs.append(f"ZT: ZTRANSVERSE, BROAD_BAND=1, RS={zt.Rs * zt.beta / lr.betay:.12g}, Q={zt.Q:.12g}, "
                    f"FREQ={zt.fr:.12g}, BIN_SIZE={dt:.6g}, N_BINS={nb}, XFACTOR=0")
        line.append("ZT")
    defs.append("RING: LINE=(" + ", ".join(line) + ")")
    return "\n".join(defs) + "\n"


def _run(lr, Q, n_part, turns, zl=None, zt=None, y0=0.0, tag="c", seed=987654321):
    os.makedirs(ed.DIAG, exist_ok=True)
    open(os.path.join(ed.DIAG, f"{tag}.lte"), "w", encoding="utf-8", newline="\n").write(_lattice(lr, Q, zl, zt, tag=tag))
    st = lr.sigma_t()
    ele = f"""&run_setup
  lattice = "{tag}.lte", use_beamline = "RING", p_central_mev = {lr.E / 1e6:.12g}, default_order = 1,
  random_number_seed = {seed},
&end
&run_control n_passes = {turns} &end
&bunched_beam
  n_particles_per_bunch = {n_part}, emit_x = {lr.eps_x:.12g}, beta_x = {lr.betax:.12g}, alpha_x = 0,
  emit_y = {lr.eps_y:.12g}, beta_y = {lr.betay:.12g}, alpha_y = 0, sigma_dp = {lr.sigma_delta:.12g},
  sigma_s = {st * co.C_LIGHT:.12g}, distribution_type[0] = "gaussian", "gaussian", "gaussian",
  distribution_cutoff[0] = 5, 5, 5, enforce_rms_values[0] = 1, 1, 1, centroid[2] = {y0:.12g},
&end
&track &end
"""
    ed.run(f"{tag}.ele", ele, timeout=7200)
    w = ed.columns(os.path.join(ed.DIAG, f"{tag}.w"), ["Pass", "Ct", "St", "Sdelta", "Cy", "Cyp", "Particles"])
    return w


def _ours(lr, Q, n_part, turns, imp, y0=0.0, seed=3):
    fill = np.zeros(lr.h); fill[0] = max(Q, 1e-21)
    beam = co.Beam(lr, fill, n_macro=n_part, seed=seed)
    beam.uy += y0 / math.sqrt(lr.betay)
    trk = co.Tracker(lr, beam, imp, long_range=False, window=300e-12, nb=1200, transverse=bool(imp.of("y")))
    rec = []
    for n in range(turns):
        trk.step()
        c = beam.centroids(); sz = beam.sizes()
        rec.append((n, c[4, 0], sz[2, 0], sz[3, 0], c[2, 0] * math.sqrt(lr.betay), c[3, 0] / math.sqrt(lr.betay)))
    return np.array(rec)


def early_growth(t, a, top=30.0, skip=0.02):
    """Рост на начальном экспоненциальном участке: от skip·записи до первого превышения top·a0 (дальше —
    насыщение и декогеренция; по второй половине записи быстрый рост не измерить)."""
    a = np.abs(np.asarray(a, float)); t = np.asarray(t, float)
    i0 = max(int(skip * len(a)), 1)
    over = np.flatnonzero(a > top * a[0])
    k = int(over[0]) if over.size else len(a)
    if k - i0 < 10:
        i0 = 1
    if k - i0 < 3:
        k = min(len(a), i0 + 10)
    return float(np.polyfit(t[i0:k], np.log(a[i0:k]), 1)[0])


def main(parts=("long", "tmci")):
    import json
    t0 = time.time()
    lr0, extra = cc.ring26()
    lr = _lumped(lr0)
    f0 = 1 / lr.T0
    zl = im.Resonator(cc.IMP["zn"] * cc.IMP["f_long"] / f0, 1.0, cc.IMP["f_long"], "z")
    prev = os.path.join(cc.OUT, "elegant.json")
    out = json.load(open(prev, encoding="utf-8")) if os.path.exists(prev) and "long" not in parts else \
        dict(ring=lr.__dict__, zl=dict(Rs=zl.Rs, fr=zl.fr), long=[], tmci=[])
    out["tmci"] = [] if "tmci" in parts else out.get("tmci", [])
    # (1) удлинение сгустка
    turns, npart = 9000, 20000
    t_ref_el = None
    for I in ((0.0, 0.5, 1.0, 1.5) if "long" in parts else ()):
        Q = I * 1e-3 * lr.T0
        w = _run(lr, max(Q, 1e-21), npart, turns, zl=zl, tag="cl")
        m = w["Pass"] >= turns - 3000
        ours = _ours(lr, Q, npart, turns, im.Impedance([zl]))
        mo = ours[:, 0] >= turns - 3000
        # центр сгустка у elegant — абсолютное время; сдвиг — относительно нулевого тока
        ct = float(np.mean(w["Ct"][m]))
        if t_ref_el is None:
            t_ref_el = ct
        row = dict(Ib_mA=I, elegant=dict(dt_center=ct - t_ref_el, sigma_t=float(np.mean(w["St"][m])),
                                         sigma_delta=float(np.mean(w["Sdelta"][m]))),
                   ours=dict(center=float(np.mean(ours[mo, 1])), sigma_t=float(np.mean(ours[mo, 2])),
                             sigma_delta=float(np.mean(ours[mo, 3]))))
        out["long"].append(row)
        print(f"{I} мА: σt elegant {row['elegant']['sigma_t'] * 1e12:.3f} / наш {row['ours']['sigma_t'] * 1e12:.3f} пс; "
              f"σδ {row['elegant']['sigma_delta']:.4e} / {row['ours']['sigma_delta']:.4e}; сдвиг центра "
              f"{row['elegant']['dt_center'] * 1e12:+.3f} / {row['ours']['center'] * 1e12:+.3f} пс  "
              f"[{time.time() - t0:.0f} с]", flush=True)
    # (2) вертикальный рост одиночного сгустка, ξ = 0
    zt = im.Resonator(2.0e6, 1.0, cc.IMP["f_trans"], "y", beta=lr.betay)
    turns, npart = 3000, 10000
    for I in ((0.1, 0.2, 0.3, 0.5, 0.8, 1.1, 1.5, 2.0) if "tmci" in parts else ()):
        Q = I * 1e-3 * lr.T0
        w = _run(lr, Q, npart, turns, zl=zl, zt=zt, y0=1e-6, tag="ct")
        a_el = np.hypot(w["Cy"], lr.betay * w["Cyp"])
        ours = _ours(lr, Q, npart, turns, im.Impedance([zl, zt]), y0=1e-6)
        a_us = np.hypot(ours[:, 4], lr.betay * ours[:, 5])
        g_el = early_growth(w["Pass"] * lr.T0, a_el)
        g_us = early_growth(ours[:, 0] * lr.T0, a_us)
        out["tmci"].append(dict(Ib_mA=I, growth_elegant=g_el, growth_ours=g_us, amp_end_elegant=float(a_el[-1]),
                                amp_end_ours=float(a_us[-1]), trace_elegant=(a_el[::10] * 1e6).tolist(),
                                trace_ours=(a_us[::10] * 1e6).tolist()))
        print(f"TMCI {I} мА: рост elegant {g_el:+.1f} / наш {g_us:+.1f} 1/с  [{time.time() - t0:.0f} с]", flush=True)
    out["zt"] = dict(Rs=zt.Rs, fr=zt.fr, beta=zt.beta)
    out["seconds"] = time.time() - t0
    cc.save("elegant", out)
