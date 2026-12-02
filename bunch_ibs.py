# -*- coding: utf-8 -*-
"""IBS и двойная ВЧ на реш. 26: равновесные εx, εy, σδ, σz при токе, удлинение сгустка гармоническим резонатором,
время жизни Тушека (инструмент 8 обзора). Сверки — с elegant (ibsEmittance, haissinski), ядром (ν_s с гармоникой) и
продольным макрочастичным трекингом.

    py -3.14 bunch_ibs.py --exp validate          # сверки → workspace/results/bunch/validate.json
    py -3.14 bunch_ibs.py --exp scan              # пассивный резонатор: расстройка × Rs при 200 мА
    py -3.14 bunch_ibs.py --exp lma               # ЛИМА трекингом ядра по ячейке (кэш lma_single.json, ~30 мин)
    py -3.14 bunch_ibs.py --exp lma-active        # то же с активным гармоническим резонатором
    py -3.14 bunch_ibs.py --exp sila26            # IBS по току сгустка: одна ВЧ / активный / пассивный, Тушек
    py -3.14 bunch_ibs.py --exp all
    py -3.14 bunch_report.py                      # → workspace/results/html/bunch_sila26.html

Параметры реш. 26 — из самой машины (ring_matrix.radiation_integrals: U0, αc, εx0, σδ0, τ; с ондуляторами,
поэтому не равны модели elegant sila2026 без них). Энергия — проектная 6 ГэВ. Ток по умолчанию 200 мА,
равномерное заполнение всех h = 1296 корзин (допущение). Связь κ = εy/εx = 0,1 (допущение, как у ibsEmittance).
Частица — паспорта машины (CppRing.particle; у СИЛА — электрон): классический радиус, масса, |q| — в IBS (ibs.*),
двойной ВЧ (DoubleRF(particle=)), Тушеке (touschek.beam(particle=)) и числе частиц сгустка.
Пассивный резонатор n = 3: Q = 31·10³ (как у SOLEIL II), Rs — параметр скана.
"""
import argparse
import json
import math
import os
import subprocess
import sys
import time

os.environ.setdefault("SS_SECTOR", "1")
import numpy as np

import ring_analysis as ra
import ring_cpp as rc
import ring_matrix as rm
from synchrotronsim import dualrf as dr, ibs

LAT = 26
RF_V, RF_H = 8.0, 1296.0
OUT = os.path.join("workspace", "results", "bunch")
C = dr.C_LIGHT


def save(name, d):
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, f"{name}.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(d, f, ensure_ascii=False, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    print(f"  → {p}")


# ---------------------------------------------------------------- машина
def machine():
    """Параметры реш. 26 (с ондуляторами) и оптика для IBS/Тушека."""
    r = rc.CppRing(lattice=LAT, rf=dict(volt_mv=RF_V, harmonic=RF_H, phase_deg=165.0), radiation="off",
                   design_mev=6000.0, apertures=None)
    ri = rm.radiation_integrals(r)
    opt = ibs.optics(r)
    tw = ra.twiss(r)
    C_m = float(r.circumference)
    p = r.particle                                          # частица машины: у электрона — None (прежний путь)
    pdict = None if (p.is_electron and p.charge == -1.0) else p.as_dict()
    r.close()
    rad = dict(ex0=ri["ex0"], sp0=ri["Sdelta0"], taux=ri["taux"], tauy=ri["tauy"], taup=ri["taudelta"])
    base = dict(E_mev=6000.0, U0_mev=ri["U0"], alphac=ri["alphac"], circumference=C_m, h=RF_H, V1_mv=RF_V,
                sigma_delta=ri["Sdelta0"])
    if pdict is not None:
        base["particle"] = pdict                            # → DoubleRF(particle=)
    return dict(ri=ri, rad=rad, base=base, opt=opt, tw=tw, C=C_m, particle=pdict)


def rf_model(base, mode, sd=None, current=0.2, Rs=None, Q=31000.0, df=None):
    kw = dict(base)
    if sd is not None:
        kw["sigma_delta"] = sd
    if mode == "single":
        return dr.DoubleRF(**kw)
    if mode == "active":
        fp = dr.flat_potential(kw["V1_mv"], kw["U0_mev"], 3)
        return dr.DoubleRF(**kw, active=dict(n=3, V_mv=fp["Vh"], phi=fp["phih"]), phi1=fp["phi1"])
    if mode == "passive":
        return dr.DoubleRF(**kw, passive=[dict(n=3, Rs_ohm=Rs, Q=Q, detune_hz=df)], current_a=current)
    raise ValueError(mode)


# ---------------------------------------------------------------- сверки
def _el(args, cwd):
    import elegant_diag as ed
    return subprocess.run([ed._exe(args[0])] + args[1:], cwd=cwd, capture_output=True, text=True)


def validate():
    import elegant_diag as ed
    out = {}
    twi = "sila2026_driving.twi"
    if not os.path.exists(os.path.join(ed.DIAG, twi)):
        raise SystemExit("нет twiss elegant sila2026 — сначала verify_elegant (машина sila2026)")
    cols = ["s", "betax", "alphax", "etax", "etaxp", "betay", "alphay", "etay", "etayp"]
    c = ed.columns(twi, cols)
    opt = ibs.optics_from_twiss({k: np.asarray(c[k], float) for k in cols}, np.asarray(c["s"], float), float(c["s"][-1]))
    P = ed.parameters(twi, ["taux", "tauy", "taudelta", "ex0", "Sdelta0", "U0", "alphac"])
    rad = dict(ex0=P["ex0"], sp0=P["Sdelta0"], taux=P["taux"], tauy=P["tauy"], taup=P["taudelta"])
    # (1) скорости: Б–М ≡ Нагайцев; локальные скорости elegant / наши = общий для плоскостей множитель (логарифм)
    _el(["ibsEmittance", twi, "ibs_v.sdds", "-charge=1", "-coupling=0.1", f"-RF=Voltage={RF_V},harmonic={int(RF_H)}",
         "-growthRatesOnly"], ed.DIAG)
    p = ed.parameters("ibs_v.sdds", ["xGrowthRateInitial", "yGrowthRateInitial", "zGrowthRateInitial", "emitxInput",
                                     "emityInput", "sigmaDeltaInput", "sigmaz0", "Particles"])
    ex, ey, sp, ss, N = (p[k] for k in ("emitxInput", "emityInput", "sigmaDeltaInput", "sigmaz0", "Particles"))
    t0 = time.time(); bm = ibs.bm_rates(opt, ex, ey, sp, ss, N, 6000.0, clog=1.0, local=True); t1 = time.time()
    na = ibs.nagaitsev_rates(opt, ex, ey, sp, ss, N, 6000.0, clog=1.0)
    lc = ed.columns("ibs_v.sdds", ["dIBSRatex", "dIBSRatel"])
    loc = bm[3]
    m = np.abs(loc["gx"]) > 1e-3 * np.max(np.abs(loc["gx"]))
    Lx = np.asarray(lc["dIBSRatex"])[m] / loc["gx"][m]
    Lz = np.asarray(lc["dIBSRatel"])[m] / loc["gp"][m]
    out["rates"] = dict(bm=list(bm[:3]), nagaitsev=list(na), elegant=[p["xGrowthRateInitial"], p["yGrowthRateInitial"],
                                                                      p["zGrowthRateInitial"]],
                        bm_vs_nag=float(max(abs(a / b - 1) for a, b in zip(bm[:3], na))),
                        el_log_x=[float(Lx.min()), float(Lx.max())], el_log_xz=float(np.max(np.abs(Lx / Lz - 1))),
                        our_log=float(ibs._avg(opt, ibs.coulomb_log(opt, ex, ey, sp, 6000.0))), t_bm=t1 - t0)
    print(f"[IBS] Б–М/Нагайцев − 1 ≤ {out['rates']['bm_vs_nag']:.1e}; локальный логарифм elegant "
          f"{Lx.min():.2f}…{Lx.max():.2f} (x и z различаются ≤ {out['rates']['el_log_xz']:.1e}); наш ⟨log⟩ {out['rates']['our_log']:.2f}")
    # (2) равновесие против ibsEmittance
    rows = []
    for k in (0.01, 0.1, 1.0):
        for q in (0.1, 0.5, 1.0, 2.0):
            _el(["ibsEmittance", twi, "ibs_e.sdds", f"-charge={q}", f"-coupling={k}", f"-RF=Voltage={RF_V},harmonic={int(RF_H)}"], ed.DIAG)
            e = ed.parameters("ibs_e.sdds", ["emitx", "emity", "sigmaDelta", "sigmaz", "sigmaz0", "Particles", "emitxInput"])
            _el(["ibsEmittance", twi, "ibs_g.sdds", f"-charge={q}", f"-coupling={k}", f"-RF=Voltage={RF_V},harmonic={int(RF_H)}",
                 "-growthRatesOnly"], ed.DIAG)
            g0 = ed.parameters("ibs_g.sdds", ["emitxInput", "emityInput", "sigmaDeltaInput", "sigmaz0", "Particles"])
            rx = np.asarray(ed.columns("ibs_g.sdds", ["dIBSRatex"])["dIBSRatex"], float)
            *_, lo = ibs.bm_rates(opt, g0["emitxInput"], g0["emityInput"], g0["sigmaDeltaInput"], g0["sigmaz0"],
                                  g0["Particles"], 6000.0, clog=1.0, local=True)
            L = np.where(lo["gx"] != 0, rx / np.where(lo["gx"] == 0, 1, lo["gx"]), np.nan)
            L = np.where(np.isfinite(L), L, np.nanmedian(L))
            rad["ss0"] = e["sigmaz0"]
            a = ibs.equilibrium(opt, rad, e["Particles"], 6000.0, coupling=k, clog=L)
            b = ibs.equilibrium(opt, rad, e["Particles"], 6000.0, coupling=k)
            rows.append(dict(coupling=k, charge_nc=q, el=dict(ex=e["emitx"], sp=e["sigmaDelta"], ss=e["sigmaz"], ex_in=e["emitxInput"]),
                             our_ellog=dict(ex=a["ex"], sp=a["sp"], ss=a["ss"]), our=dict(ex=b["ex"], sp=b["sp"], ss=b["ss"], clog=b["clog"])))
            print(f"  κ={k:<4} q={q:<3} нКл: εx elegant {e['emitx']*1e12:.3f} пм | наш (лог elegant) {a['ex']*1e12:.3f}"
                  f" ({(a['ex']/e['emitx']-1)*100:+.2f} %) | наш {b['ex']*1e12:.3f} ({(b['ex']/e['emitx']-1)*100:+.2f} %)")
    out["equilibrium"] = rows
    # (3) Хаиссински против elegant haissinski: одна ВЧ и плоский потенциал (активный)
    L_ring = float(np.asarray(ed.columns(twi, ["s"])["s"])[-1])
    base = dict(E_mev=6000.0, U0_mev=P["U0"], alphac=P["alphac"], circumference=L_ring, h=RF_H, V1_mv=RF_V,
                sigma_delta=P["Sdelta0"])
    fp = dr.flat_potential(RF_V, P["U0"], 3)
    IP = "-integrationParameters=deltaTime=0.5e-12,points=4000,iterations=1000,fraction=0.05,tolerance=1e-10"
    hs = {}
    for name, extra, model in (
            ("одна ВЧ", [f"-RF=Voltage={RF_V * 1e6},harmonic={int(RF_H)}"], dr.DoubleRF(**base)),
            ("плоский потенциал", [f"-RF=Voltage={RF_V * 1e6},harmonic={int(RF_H)},phase={(math.pi - fp['phi1']) - math.asin(P['U0'] / RF_V)!r}",
                                   f"-harmonicCavity=Voltage={fp['Vh'] * 1e6!r},harmonicFactor=3,phase={math.pi - fp['phih']!r}"],
             dr.DoubleRF(**base, active=dict(n=3, V_mv=fp["Vh"], phi=fp["phih"]), phi1=fp["phi1"]))):
        _el(["haissinski", twi, "hs_v.sdds", "-model=R=0", "-charge=1e-15", "-steps=1", "-outputLastStepOnly"] + extra + [IP], ed.DIAG)
        cc = ed.columns("hs_v.sdds", ["Time", "Density"])
        tau, d = np.asarray(cc["Time"]), np.asarray(cc["Density"])
        d = d / np.trapezoid(d, tau)
        mt = np.trapezoid(tau * d, tau)
        st = math.sqrt(np.trapezoid((tau - mt) ** 2 * d, tau))
        s = model.solve(span=0.6, n_grid=12001)
        rho_el = np.interp(-s["t"], tau, d, left=0, right=0)            # elegant: время — опережение (τ = −t)
        hs[name] = dict(el_sigma_z=st * C, our_sigma_z=s["sigma_t"] * C, rel=s["sigma_t"] / st - 1,
                        prof=float(np.max(np.abs(rho_el - s["rho"])) / np.max(s["rho"])),
                        t=s["t"].tolist(), rho=s["rho"].tolist(), rho_el=rho_el.tolist())
        print(f"[Хаиссински] {name}: σz elegant {st*C*1e3:.4f} мм, наш {s['sigma_t']*C*1e3:.4f} мм ({(s['sigma_t']/st-1)*100:+.3f} %),"
              f" профиль {hs[name]['prof']:.1e}")
    out["haissinski"] = hs
    # (4) ядро с гармоническим резонатором: ν_s(амплитуды) 6D-трекингом без излучения против потенциала
    out["kernel_nus"] = kernel_nus()
    # (5) продольный макрочастичный трекинг против Хаиссински (реш. 26)
    out["long_track"] = long_track()
    save("validate", out)
    return out


def kernel_nus(N=12000):
    rf = dict(volt_mv=RF_V, harmonic=RF_H, phase_deg=180.0, harm_n=3, harm_volt_mv=RF_V / 3.0, harm_phase_deg=0.0)
    r = rc.CppRing(lattice=LAT, rf=rf, radiation="off", design_mev=6000.0, apertures=None)
    r0 = rc.CppRing(lattice=LAT, radiation="off", design_mev=6000.0, apertures=None)
    alphac = float(ra.twiss(r0)["alphac"]); r0.close()
    co = np.asarray(ra.closed_orbit(r, dims=6), float)
    lam = r.circumference / RF_H
    tc = round(co[4] / lam) * lam                         # точный ноль V: у плоского потенциала поиск орбиты неточен
    amps = np.array([10e-3, 15e-3, 20e-3, 28e-3, 35e-3])
    st = np.tile(co, (len(amps), 1)); st[:, 4] = tc + amps
    t0 = time.time()
    tb = r.track_tbt(st, N)
    Cm = r.circumference
    r.close()
    m = dr.DoubleRF(E_mev=6000.0, U0_mev=0.0, alphac=alphac, circumference=Cm, h=RF_H, V1_mv=RF_V, sigma_delta=1e-3,
                    active=dict(n=3, V_mv=RF_V / 3.0, phi=0.0), phi1=math.pi)
    s = m.solve(span=0.6)
    nus_a = dr.synchrotron_tune(s, m.eta, m.T0, amps / C)
    nus_t = []
    for i in range(len(amps)):
        z = tb[i][:N, 5] - np.mean(tb[i][:N, 5])
        sp = np.abs(np.fft.rfft(z * np.hanning(N), 64 * N)); fr = np.fft.rfftfreq(64 * N)
        nus_t.append(float(fr[np.argmax(sp[1:]) + 1]))
    for a, x, y in zip(amps, nus_t, nus_a):
        print(f"[ядро] амплитуда {a*1e3:.0f} мм: ν_s трекинг {x:.6f}, по потенциалу {y:.6f} ({(x/y-1)*100:+.2f} %)")
    return dict(amps_m=amps.tolist(), nus_track=nus_t, nus_potential=nus_a.tolist(), turns=N, seconds=time.time() - t0)


def long_track(n_particles=100000, n_turns=22000):
    M = machine()
    base, tau = M["base"], M["ri"]["taudelta"]
    res = {}
    for name, kw in (("одна ВЧ", dict(mode="single")), ("активный, плоский", dict(mode="active")),
                     ("пассивный 8 МОм, 15 кГц, 200 мА", dict(mode="passive", Rs=8e6, df=15e3))):
        s = rf_model(base, **kw).solve(span=0.6)
        t0 = time.time()
        tr = dr.track_longitudinal(rf_model(base, **kw), n_particles=n_particles, n_turns=n_turns, tau_delta_s=tau, n_avg=6000)
        rho_s = np.interp(tr["t"], s["t"], s["rho"])
        res[name] = dict(sigma_sol=s["sigma_t"] * C, sigma_track=tr["sigma_t"] * C, rel=tr["sigma_t"] / s["sigma_t"] - 1,
                         prof=float(np.max(np.abs(tr["rho"] - rho_s)) / np.max(rho_s)), sigma_delta_track=tr["sigma_delta"],
                         t=s["t"].tolist(), rho=s["rho"].tolist(), t_tr=tr["t"].tolist(), rho_tr=tr["rho"].tolist(),
                         hist=(np.array(tr["sigma_t_hist"]) * C).tolist(), every=tr["record_every"], seconds=time.time() - t0)
        print(f"[трекинг] {name}: σz Хаиссински {s['sigma_t']*C*1e3:.3f} мм, трекинг {tr['sigma_t']*C*1e3:.3f} мм"
              f" ({res[name]['rel']*100:+.2f} %), профиль {res[name]['prof']:.3f}")
    return res


# ---------------------------------------------------------------- пассивный резонатор: скан
def scan(current=0.2):
    M = machine()
    base = M["base"]
    fp = dr.flat_potential(base["V1_mv"], base["U0_mev"], 3)
    s0 = rf_model(base, "single").solve(span=0.6)
    rows = []
    grid = [(Rs, 31000.0, df) for Rs in (4e6, 8e6, 16e6, 32e6, 64e6)
            for df in np.concatenate([np.linspace(4e3, 40e3, 19), [50e3, 70e3, 100e3, 150e3]])]
    grid += [(Rs, 2e8, df) for Rs in (1e9, 1e10) for df in np.geomspace(0.3e3, 30e3, 15)]
    for Rs, Q, df in grid:
        if True:
            m = rf_model(base, "passive", current=current, Rs=Rs, Q=Q, df=float(df))
            try:
                s = m.solve(span=0.6)
            except Exception as e:                                          # noqa: BLE001
                rows.append(dict(Rs=Rs, Q=Q, df=float(df), error=str(e)[:200])); continue
            pi = s["passive"][0]
            rows.append(dict(Rs=Rs, Q=Q, df=float(df), sigma_z=s["sigma_t"] * C, lengthening=s["sigma_t"] / s0["sigma_t"],
                             sigma_eff=s["sigma_eff_t"] * C, eff_lengthening=s["sigma_eff_t"] / s0["sigma_eff_t"],
                             n_peaks=s["n_peaks"],
                             Vh=pi["V_amp_mv"], F=pi["F"], loss_kev=pi["loss_mev"] * 1e3, psi_deg=math.degrees(pi["psi"]),
                             phi1_deg=math.degrees(s["phi1"]), converged=s["converged"], fwhm=s["fwhm"] * C,
                             delta_acc=s["delta_acc"], mean_t=s["mean_t"]))
            r_ = rows[-1]
            print(f"  Rs {Rs/1e6:.0f} МОм Q {Q:.0e} Δf {df/1e3:5.1f} кГц: σz {r_['sigma_z']*1e3:6.3f} мм ×{r_['lengthening']:.2f}"
                  f" (по плотности ×{r_['eff_lengthening']:.2f}, горбов {r_['n_peaks']}),"
                  f" V_h {r_['Vh']:.3f} МВ, потери {r_['loss_kev']:.0f} кэВ, ψ {r_['psi_deg']:.1f}°, "
                  f"{'сошлось' if r_['converged'] else 'НЕ сошлось'}")
    save("scan", dict(current=current, flat=dict(Vh=fp["Vh"], phi1_deg=math.degrees(fp["phi1"]),
                                                  phih_deg=math.degrees(fp["phih"])),
                      single_sigma_z=s0["sigma_t"] * C, rows=rows))


# ---------------------------------------------------------------- реш. 26: IBS по току, двойная ВЧ, Тушек
def _length_factor(base, mode, sp0, current, Rs=None, df=None, Q=None):
    """Множитель длины к линейной одной ВЧ при σδ = sp (для ibs.equilibrium): σt(sp)/(σt0·sp/sp0)."""
    s_lin = rf_model(base, "single").solve(span=0.6)
    sig_lin0 = s_lin["sigma_t0"]
    cache = {}

    def lf(sp):
        key = round(sp, 12)
        if key not in cache:
            s = rf_model(base, mode, sd=sp, current=current, Rs=Rs, Q=Q or 31000.0, df=df).solve(span=0.6)
            cache[key] = (s["sigma_eff_t"] / (sig_lin0 * sp / sp0), s)          # длина по плотности (IBS, Тушек)
        return cache[key][0]
    return lf, cache


def lma(mode="single", turns=512, stride=2, rebuild=False):
    """ЛИМА трекингом ядра (touschek.lma_track: СИ, ВЧ 8 МВ; mode='active' — с гармоническим резонатором плоского
    потенциала) в точках одной ячейки (полюса ондуляторов прорежены, как co_existence), кэш lma_<mode>.json."""
    import touschek as tk
    from synchrotronsim.machines import info_of
    from synchrotronsim.store import open_store
    p = os.path.join(OUT, f"lma_{mode}.json")
    if os.path.exists(p) and not rebuild:
        with open(p, encoding="utf-8") as f:
            return json.load(f)
    inf = info_of(open_store().machine(LAT))
    M = machine()
    rf = dict(volt_mv=RF_V, harmonic=RF_H, phase_deg=165.0)
    if mode == "active":
        fp = dr.flat_potential(RF_V, M["base"]["U0_mev"], 3)
        rf = dict(volt_mv=RF_V, harmonic=RF_H, phase_deg=math.degrees(fp["phi1"]), harm_n=3, harm_volt_mv=fp["Vh"],
                  harm_phase_deg=math.degrees(fp["phih"]))
    r = rc.CppRing(lattice=LAT, rf=rf, radiation="mean", design_mev=6000.0, nsl=8, apertures=None)
    try:
        co6 = np.asarray(ra.closed_orbit(r, dims=6), float)
        devs = [str(m.dev) for m in r.mags]
        per_cell = r.n_mag // int(inf["superperiods"]) + 1
        cell = [i for i in range(min(per_cell, r.n_mag)) if not (devs[i].endswith(("UPM", "UPP")) and i % 6)]
        rows = np.array(cell[::stride], int)
        t0 = time.time()
        dp, dn = tk.lma_track(r, rows, co6, turns=turns)
        s_rows = np.asarray(r.s_out, float)[rows]
        out = dict(mode=mode, rows=rows.tolist(), s=s_rows.tolist(), dpos=dp.tolist(), dneg=dn.tolist(),
                   cells=int(inf["superperiods"]), C=float(r.circumference), turns=turns, rf=rf, seconds=time.time() - t0)
    finally:
        r.close()
    save(f"lma_{mode}", out)
    print(f"  ЛИМА ({mode}): δ+ {min(dp)*100:.2f}…{max(dp)*100:.2f} %, δ− {max(dn)*100:.2f}…{min(dn)*100:.2f} %, "
          f"{out['seconds']:.0f} с")
    return out


def _tile(s, sc, y, period):
    s0 = sc[0]
    ph = (np.asarray(sc) - s0) % period
    o = np.argsort(ph); ph, y = ph[o], np.asarray(y)[o]
    x = (np.asarray(s) - s0) % period
    return np.interp(x, np.r_[ph - period, ph, ph + period], np.r_[y, y, y])


def touschek_life(M, res, delta_rf, lma_d):
    """Время жизни Тушека [с] (Пивински, touschek.py): ЛИМА трекингом по ячейке (lma_d), по кольцу — периодически,
    ограничена высотой ВЧ-ямы данного режима delta_rf."""
    import touschek as tk
    tw = M["tw"]
    optics = {k: np.asarray(tw[k]) for k in ("betax", "alphax", "etax", "etaxp", "betay", "alphay", "etay", "etayp")}
    s = np.asarray(M["opt"]["s"])
    b = tk.beam(6000.0, res["ex"], res["ey"], res["sp"], res["ss"], res["N"], particle=M.get("particle"))
    per = lma_d["C"] / lma_d["cells"]
    dpos = np.minimum(_tile(s, lma_d["s"], lma_d["dpos"], per), delta_rf)
    dneg = np.maximum(_tile(s, lma_d["s"], lma_d["dneg"], per), -delta_rf)
    step = 4
    idx = np.arange(0, len(s), step)
    sub = {k: v[idx] for k, v in optics.items()}
    Rp, Rm = tk.local_rates(sub, b, dpos[idx], dneg[idx])
    return tk.lifetime(s[idx], Rp, Rm, circumference=M["C"])


def sila26(coupling=0.1, current_total=0.2, Rs=16e6, df=36e3, da_x=5e-3):
    """Проектный режим реш. 26. Rs, df — шунт и расстройка нормально проводящего пассивного резонатора (режим
    passive_nc, Q = 31000); сверхпроводящий passive_sc — свои фиксированные параметры. da_x не используется."""
    M = machine()
    base, rad, opt = M["base"], M["rad"], M["opt"]
    nb = int(RF_H)
    s0 = rf_model(base, "single").solve(span=0.6)
    rad = dict(rad, ss0=s0["sigma_t0"] * C)
    print(f"реш. 26: U0 {base['U0_mev']:.4f} МэВ, αc {base['alphac']:.4e}, εx0 {rad['ex0']*1e12:.2f} пм, σδ0 {rad['sp0']:.4e},"
          f" σz0 {rad['ss0']*1e3:.3f} мм, τx/τy/τδ {rad['taux']*1e3:.2f}/{rad['tauy']*1e3:.2f}/{rad['taup']*1e3:.2f} мс")
    out = dict(params=dict(base=base, rad=rad, coupling=coupling, current_total=current_total, nb=nb, Rs=Rs, df=df,
                           da_x=da_x), curves={}, design={})
    Ib = np.array([0.01, 0.03, 0.1, 0.154, 0.3, 0.6, 1.0, 2.0])             # мА на сгусток
    for mode in ("single", "active"):
        lf, cache = _length_factor(base, mode, rad["sp0"], 0.0)
        rows = []
        for ib in Ib:
            N = ibs.bunch_population(ib, M["C"], particle=M["particle"], energy_mev=6000.0)
            r_ = ibs.equilibrium(opt, rad, N, 6000.0, coupling=coupling, length_factor=lf, particle=M["particle"])
            rows.append(dict(Ib_ma=float(ib), N=N, ex=r_["ex"], ey=r_["ey"], sp=r_["sp"], ss=r_["ss"], gx=r_["gx"],
                             gp=r_["gp"], clog=r_["clog"], converged=r_["converged"]))
            print(f"  {mode:7s} {ib:5.3f} мА: εx {r_['ex']*1e12:6.2f} пм, εy {r_['ey']*1e12:5.2f}, σδ {r_['sp']*1e3:.4f}e-3,"
                  f" σz {r_['ss']*1e3:6.3f} мм")
        out["curves"][mode] = rows
    # проектный режим: 200 мА равномерно — одна ВЧ / активный плоский / пассивные НП и СП (самосогласованно с IBS)
    ib = current_total / nb * 1e3
    N = ibs.bunch_population(ib, M["C"], particle=M["particle"], energy_mev=6000.0)
    configs = (("single", "single", None, None, None), ("active", "active", None, None, None),
               ("passive_nc", "passive", float(Rs), 31000.0, float(df)), ("passive_sc", "passive", 1e10, 2e8, 4.17e3))
    for key, mode, Rs_, Q_, df_ in configs:
        lf, cache = _length_factor(base, mode, rad["sp0"], current_total, Rs=Rs_, Q=Q_, df=df_)
        r_ = ibs.equilibrium(opt, rad, N, 6000.0, coupling=coupling, length_factor=lf, particle=M["particle"])
        sol = rf_model(base, mode, sd=r_["sp"], current=current_total, Rs=Rs_, Q=Q_ or 31000.0, df=df_).solve(span=0.6)
        r_["N"] = N
        life = touschek_life(M, r_, sol["delta_acc"], lma("active" if mode == "active" else "single"))
        nob = ibs.equilibrium(opt, rad, N * 1e-9, 6000.0, coupling=coupling, length_factor=lf,
                              particle=M["particle"])                                       # без IBS (ток → 0)
        out["design"][key] = dict(Rs=Rs_, Q=Q_, df=df_, P_hc_kw=(current_total * sol["passive"][0]["loss_mev"] * 1e3
                                                             if sol["passive"] else 0.0),
                                  ex=r_["ex"], ey=r_["ey"], sp=r_["sp"], ss=r_["ss"], delta_acc=sol["delta_acc"],
                                   ss_rms=sol["sigma_t"] * C, n_peaks=sol["n_peaks"],
                                   touschek_h=life / 3600.0, ex_noibs=nob["ex"], ss_noibs=nob["ss"],
                                   passive=sol["passive"], t=sol["t"].tolist(), rho=sol["rho"].tolist(), Ib_ma=ib)
        print(f"[200 мА] {key:10s}: εx {r_['ex']*1e12:.2f} пм (без IBS {nob['ex']*1e12:.2f}), σδ {r_['sp']*1e3:.4f}e-3,"
              f" σz эфф. {r_['ss']*1e3:.2f} мм (СКО {sol['sigma_t']*C*1e3:.2f}), δ_ВЧ {sol['delta_acc']*100:.2f} %,"
              f" Тушек {life/3600:.2f} ч")
    save("sila26", out)
    return out


def main():
    sys.stdout.reconfigure(encoding="utf-8", line_buffering=True)
    ap = argparse.ArgumentParser(description="IBS и двойная ВЧ (инструмент 8)")
    ap.add_argument("--exp", default="all", help="validate | scan | sila26 | all")
    ap.add_argument("--coupling", type=float, default=0.1)
    ap.add_argument("--current", type=float, default=0.2, help="ток пучка, А (равномерно по h корзинам)")
    ap.add_argument("--rs", type=float, default=16e6,
                    help="шунт нормально проводящего пассивного резонатора (sila26, режим passive_nc), Ом")
    ap.add_argument("--detune", type=float, default=36e3,
                    help="расстройка нормально проводящего пассивного резонатора (sila26, режим passive_nc), Гц")
    ap.add_argument("--da", type=float, default=5e-3, help="(не используется: ЛИМА — трекингом, lma_*.json)")
    a = ap.parse_args()
    exps = ["validate", "scan", "lma", "sila26"] if a.exp == "all" else a.exp.split(",")
    for e in exps:
        t0 = time.time()
        print(f"=== {e}")
        if e == "validate":
            validate()
        elif e == "scan":
            scan(a.current)
        elif e == "lma":
            lma("single", rebuild=True)
        elif e == "lma-active":
            lma("active", rebuild=True)
        elif e == "sila26":
            sila26(a.coupling, a.current, a.rs, a.detune, a.da)
        print(f"    {time.time() - t0:.0f} с")


if __name__ == "__main__":
    main()
