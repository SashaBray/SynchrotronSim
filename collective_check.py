# -*- coding: utf-8 -*-
"""Опыт инструмента 15: импеданс, вейки, посгустковая ОС (synchrotronsim.impedance, synchrotronsim.collective).

    py -3.14 collective_check.py validate    # сверки: соглашения Z↔W, полюса RW, многосгустковая теория ≡ трекинг,
                                             # Хаиссински ≡ трекинг, сдвиг моды 0 ≡ фактор удара, ОС ≡ формула
    py -3.14 collective_check.py elegant     # независимая сверка с elegant (ILMATRIX+SREFFECTS+RFCA+ZLONGIT/ZTRANSVERSE)
    py -3.14 collective_check.py long        # СИЛА-26: удлинение сгустка и порог микроволновой по току (3 варианта |Z/n|)
    py -3.14 collective_check.py tmci        # СИЛА-26: TMCI/head-tail по току при ξ = 0 … проектной
    py -3.14 collective_check.py cb          # СИЛА-26: многосгустковая неустойчивость от резистивной стенки, 200 мА
    py -3.14 collective_check.py fb          # СИЛА-26: посгустковая ОС — подавление, удар, шум пикапа
Итоги — workspace/results/collective/*.json; отчёт — collective_report.py.

МОДЕЛЬ ИМПЕДАНСА СИЛА-26 — ДОПУЩЕНИЕ (своей модели нет), числа-ориентиры из литературы
(research_notes/Ориентиры для пункта 15/impedance_wakes.md):
  продольный BBR Q = 1, f_r = 20 ГГц, |Z/n| = 0,3 Ом (EBS: 0,35 Ом в модели; Diamond-II 0,20–0,22; APS-U 0,155 —
    только геометрия); варианты 0,15 / 0,3 / 0,6 Ом (у EBS реальный порог микроволновой в 2,7 раза ниже модели);
  поперечный: фактор удара по вертикали — как у модели EBS (наклон тюна −5·10⁻³/мА при 844 м), пересчитан на
    периметр СИЛА (×1110/844): k_y,эфф = 1,76·10¹⁷ В/Кл; по горизонтали 0,15 от вертикали (EBS: модель 0,1, замер
    0,16). Широкополосная часть — резонатор Q = 1, 15 ГГц, остальное — короткий вейк резистивной стенки;
  резистивная стенка: кольцо — медь Ø22 мм (как арки MAX IV / APS-U), L = C − ΣL_ИД, β — средние по кольцу;
    38 вакуумных ондуляторов по 0,55 м (CPMU18), полузазор 2,4 мм, медная фольга, плоская камера (Ёкоя π²/12 по y,
    π²/24 по x), β — в середине прямых промежутков.
"""
import json
import math
import os
import sys
import time

os.environ.setdefault("SS_SECTOR", "1")
for _v in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np

from synchrotronsim import collective as co
from synchrotronsim import impedance as im

OUT = os.path.join("workspace", "results", "collective")
KAPPA = 0.1                                   # связь εy/εx (допущение, как в инструменте 8)
EBS_SLOPE_Y = 5.0e-3 / 1e-3                   # 1/А, модель EBS (IPAC2021 MOPAB117)
EBS = dict(C=844.39, E=6e9)
IMP = dict(zn=0.2, f_long=20e9, f_trans=15e9, kx_ratio=0.15,
           chamber=dict(b=0.011, sigma=5.8e7), ids=dict(n=38, L=0.55, g=2.4e-3, sigma=5.8e7))


def save(name, obj):
    os.makedirs(OUT, exist_ok=True)

    def conv(o):
        if isinstance(o, dict):
            return {str(k): conv(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [conv(v) for v in o]
        if isinstance(o, np.ndarray):
            return conv(o.tolist())
        if isinstance(o, (complex, np.complexfloating)):
            return [conv(float(np.real(o))), conv(float(np.imag(o)))]
        if isinstance(o, (np.floating, float)):
            v = float(o)
            return v if math.isfinite(v) else None
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.bool_,)):
            return bool(o)
        return o

    with open(os.path.join(OUT, f"{name}.json"), "w", encoding="utf-8") as f:
        json.dump(conv(obj), f, ensure_ascii=False)
    print(f"→ {OUT}/{name}.json", flush=True)


# ============================================================================== кольцо и импеданс
def ring26(refresh=False):
    """Сосредоточенная карта СИЛА-26 из ядра (кэш JSON): частоты, хроматизм, ADTS, излучение, ВЧ 8 МВ/1296;
    плюс средние β по кольцу и β в серединах длинных промежутков (для импеданса)."""
    p = os.path.join(OUT, "ring26.json")
    if os.path.exists(p) and not refresh:
        d = json.load(open(p, encoding="utf-8"))
        lr = co.LumpedRing(**d["ring"])
        return lr, d["extra"]
    import ring_analysis as ra
    import ring_cpp as rc
    from synchrotronsim.machines import LATTICE_INFO
    V, h = LATTICE_INFO[26]["rf"]
    r = rc.CppRing(lattice=26, design_mev=6000.0, nsl=5, radiation="off", apertures=None,
                   rf=dict(volt_mv=V, harmonic=h, phase_deg=180.0))
    lr = co.LumpedRing.from_ring(r, name="СИЛА-26")
    tw = ra.twiss(r)                                           # индекс k = выход элемента k − 1 (k = 0 — старт)
    s = np.asarray(tw["s"], float)
    bx, by = np.asarray(tw["betax"]), np.asarray(tw["betay"])
    ax, ay = np.asarray(tw["alphax"]), np.asarray(tw["alphay"])
    ds = np.diff(s)
    mean_bx = float(np.sum(0.5 * (bx[1:] + bx[:-1]) * ds) / np.sum(ds))   # трапеция по узлам (оценка)
    mean_by = float(np.sum(0.5 * (by[1:] + by[:-1]) * ds) / np.sum(ds))
    st = []                                                    # ондуляторы: группы полюсов und_UP*/und_UE*
    names = list(getattr(r, "names", []) or [])
    idx = [j for j, nm in enumerate(names) if nm.startswith(("und_UP", "und_UE"))]
    if idx:
        groups, cur = [], [idx[0]]
        for j in idx[1:]:
            if r.s_in[j] - r.s_out[cur[-1]] > 1.0:
                groups.append(cur); cur = [j]
            else:
                cur.append(j)
        groups.append(cur)
        for g in groups:
            k = np.array(g) + 1
            st.append((float(0.5 * (r.s_in[g[0]] + r.s_out[g[-1]])), float(bx[k].mean()), float(by[k].mean()),
                       float(r.s_out[g[-1]] - r.s_in[g[0]])))
    r.close()
    # равновесный вертикальный эмиттанс — связь κ (допущение)
    lr.eps_y = KAPPA * lr.eps_x
    extra = dict(mean_betax=mean_bx, mean_betay=mean_by, straights=st)
    os.makedirs(OUT, exist_ok=True)
    d = {k: (list(v) if isinstance(v, tuple) else v) for k, v in lr.__dict__.items()}
    json.dump(dict(ring=d, extra=extra), open(p, "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    return lr, extra


def model26(lr, extra, zn=None, ky_scale=1.0, rw=True, bbr_t=True, long=True):
    """Импеданс СИЛА-26 (допущение, см. модуль-docstring): продольный BBR; поперечные BBR (по горизонтали и
    вертикали) так, чтобы вместе с коротким вейком резистивной стенки фактор удара при естественной длине был
    k_y,эфф(EBS → периметр СИЛА)·ky_scale и 0,15 от него по x; резистивная стенка кольца и камер ИД."""
    zn = IMP["zn"] if zn is None else zn
    f0 = 1.0 / lr.T0
    comps = []
    if long:                                  # Rs — по ЭФФЕКТИВНОМУ |Z/n| при естественной длине (как в литературе)
        unit = im.z_over_n_effective(im.Impedance([im.Resonator(1.0, 1.0, IMP["f_long"], "z")]), lr.sigma_t(), f0)
        comps.append(im.Resonator(zn / unit, 1.0, IMP["f_long"], "z", name="BBR∥"))
    if rw:
        ch, idp = IMP["chamber"], IMP["ids"]
        Lr = lr.C - idp["n"] * idp["L"]
        st = extra["straights"]
        bxi = float(np.mean([q[1] for q in st])) if st else lr.betax
        byi = float(np.mean([q[2] for q in st])) if st else lr.betay
        comps += [im.ResistiveWall(Lr, ch["b"], ch["sigma"], "x", 1.0, extra["mean_betax"], name="RW кольцо x"),
                  im.ResistiveWall(Lr, ch["b"], ch["sigma"], "y", 1.0, extra["mean_betay"], name="RW кольцо y"),
                  im.ResistiveWall(idp["n"] * idp["L"], idp["g"], idp["sigma"], "x", math.pi ** 2 / 24, bxi,
                                   name="RW ИД x"),
                  im.ResistiveWall(idp["n"] * idp["L"], idp["g"], idp["sigma"], "y", math.pi ** 2 / 12, byi,
                                   name="RW ИД y")]
    if bbr_t:
        st0 = lr.sigma_t()
        k_target_y = 4 * math.pi * EBS["E"] * EBS_SLOPE_Y / (EBS["C"] / co.C_LIGHT) * (lr.C / EBS["C"]) * ky_scale
        for pl, kt in (("y", k_target_y), ("x", IMP["kx_ratio"] * k_target_y)):
            k_rw = im.kick_factor(im.Impedance([c for c in comps if c.plane == pl]), st0, pl) if rw else 0.0
            unit = im.kick_factor(im.Impedance([im.Resonator(1.0, 1.0, IMP["f_trans"], pl, beta=1.0)]), st0, pl)
            Rs = max(kt - k_rw, 0.0) / unit
            comps.append(im.Resonator(Rs, 1.0, IMP["f_trans"], pl, beta=1.0, name=f"BBR⊥{pl} (β-взвеш.)"))
    return im.Impedance(comps)


def describe(imp):
    out = []
    for c in imp.components:
        if isinstance(c, im.Resonator):
            out.append(dict(name=c.name, kind="BBR", plane=c.plane, Rs=c.Rs, Q=c.Q, fr=c.fr, beta=c.beta))
        else:
            out.append(dict(name=c.name, kind="RW", plane=c.plane, L=c.L, b=c.b, sigma=c.sigma, yokoya=c.yokoya,
                            beta=c.beta))
    return out


def haissinski_tau(lr, imp, Ib, half=300e-12, n=2401):
    tau = np.linspace(-half, half, n)
    K = imp.bin_kernel(tau[1] - tau[0], tau.size, "z")
    lam, Vw, info = im.haissinski(tau, lr.voltage(tau), lr.U0, lr.E, lr.eta, lr.T0, lr.sigma_delta, Ib * lr.T0, K)
    return tau, lam, info


def sampler_from(tau, lam):
    cdf = np.cumsum(lam)
    cdf /= cdf[-1]
    return lambda rng, n: np.interp(rng.random(n), cdf, tau)


# ============================================================================== сверки
def validate():
    t0 = time.time()
    lr, extra = ring26()
    res = dict(ring=lr.__dict__, extra=extra)
    st0 = lr.sigma_t()
    # 1. соглашения: частотные интегралы против временной области и аналитики
    rw = im.ResistiveWall(1000.0, 0.011, 5.8e7, "y", beta=5.0)
    A = rw._A() * rw.beta
    bz = im.Impedance([im.Resonator(22e3, 1.0, 20e9, "z")])
    by = im.Impedance([im.Resonator(1e6, 1.0, 15e9, "y", beta=5.0)])
    res["conventions"] = dict(
        k_loss=[im.loss_factor(bz, st0), im.loss_factor_time(bz, st0)],
        k_y_bbr=[im.kick_factor(by, st0, "y"), im.kick_factor_time(by, st0, "y")],
        k_y_rw=[im.kick_factor(im.Impedance([rw]), st0, "y"), im.kick_factor_time(im.Impedance([rw]), st0, "y", n=40001),
                A * math.gamma(0.25) / (2 * math.sqrt(2 * math.pi * st0))])
    print("соглашения:", res["conventions"], flush=True)
    # 2. полюса резистивной стенки
    P = rw.poles(lr.Trf, 300 * lr.T0)
    tt = np.logspace(math.log10(lr.Trf), math.log10(300 * lr.T0), 500)
    res["rw_poles"] = dict(n=len(P), max_rel_err=float(np.max(np.abs(im.poles_wake(P, tt) / rw.wake(tt) - 1))))
    print("полюса RW:", res["rw_poles"], flush=True)
    # 3. многосгустковая теория ≡ трекинг: жёсткие сгустки, резистивная стенка, 200 мА, M = 1296
    imp = model26(lr, extra, bbr_t=False, long=False)
    M = lr.h
    fill = co.uniform_fill(lr.h, 0.2, lr.T0)
    q = fill[0]
    rows = []
    for pl in ("y",):
        Pw = imp.poles(pl, lr.Trf, 300 * lr.T0)
        nu = lr.nuy if pl == "y" else lr.nux
        d_p = im.cb_tune_shifts_poles(Pw, M, nu, q / lr.E, lr.T0)
        d_z = im.cb_tune_shifts_impedance(lambda f: imp.impedance(f, pl), M, nu, q / lr.E, lr.T0, p_max=3000)
        g_p, g_z = im.growth_rate(d_p, lr.T0), im.growth_rate(d_z, lr.T0)
        mu = int(np.argmax(g_p))
        ring0 = co.LumpedRing(**{**lr.__dict__, "rf": [], "xi_x": (0.0,), "xi_y": (0.0,), "axx": 0.0, "axy": 0.0,
                                 "ayy": 0.0})
        beam = co.Beam(ring0, fill, n_macro=1)
        rng = np.random.default_rng(1)
        beam.uy[:] = 1e-7 * rng.standard_normal(M); beam.py[:] = 1e-7 * rng.standard_normal(M)
        trk = co.Tracker(ring0, beam, imp, short_range=False, long_range=True, t_max=300 * lr.T0, radiation=False,
                         longitudinal=False)
        N = 1500
        amp = []
        for n in range(N):
            trk.step()
            if n % 5 == 0:
                amp.append(co.mode_amplitudes(beam.uy, beam.py, M, nu)[[mu, int(np.argsort(g_p)[-2])]])
        amp = np.array(amp)
        tt = np.arange(0, N, 5) * lr.T0
        g_tr = co.growth_fit(tt, amp[:, 0], (0.5, 1.0))
        rows.append(dict(plane=pl, mode=mu, growth_poles=float(g_p[mu]), growth_impedance=float(g_z[mu]),
                         growth_tracking=g_tr, tau_ms=1e3 / float(g_p[mu]),
                         mode2=int(np.argsort(g_p)[-2]), growth2_poles=float(np.sort(g_p)[-2]),
                         growth2_tracking=co.growth_fit(tt, amp[:, 1], (0.5, 1.0)),
                         spectrum=g_p.tolist()))
        print(f"многосгустковая {pl}: мода {mu}, рост полюса {g_p[mu]:.2f} / импеданс {g_z[mu]:.2f} / трекинг "
              f"{g_tr:.2f} 1/с  [{time.time() - t0:.0f} с]", flush=True)
    res["cb"] = rows
    # 4. Хаиссински ≡ трекинг (продольный BBR, только продольное движение)
    imp_l = model26(lr, extra, rw=False, bbr_t=False)
    hs = []
    for Ib in (0.0, 0.05e-3, 0.1e-3):                         # ниже порога микроволновой (у реш. 26 он низкий)
        tau, lam, info = haissinski_tau(lr, imp_l, Ib)
        m, s = im.moments(tau, lam)
        fill = np.zeros(lr.h); fill[0] = max(Ib * lr.T0, 1e-21)
        beam = co.Beam(lr, fill, n_macro=40000, tau_sampler=sampler_from(tau, lam), seed=3)
        trk = co.Tracker(lr, beam, imp_l, long_range=False, window=120e-12, nb=480, transverse=False)
        rec = []
        for n in range(4000):
            trk.step()
            if n >= 1000 and n % 5 == 0:
                c = beam.centroids(); sz = beam.sizes()
                rec.append((c[4, 0], sz[2, 0], sz[3, 0]))
        rec = np.array(rec)
        hs.append(dict(Ib_mA=Ib * 1e3, haissinski=[m, s], tracking=[float(rec[:, 0].mean()), float(rec[:, 1].mean()),
                                                                      float(rec[:, 2].mean())], info=info))
        print(f"Хаиссински {Ib * 1e3:g} мА: центр {m * 1e12:+.3f}/{rec[:, 0].mean() * 1e12:+.3f} пс, σ "
              f"{s * 1e12:.3f}/{rec[:, 1].mean() * 1e12:.3f} пс, σδ трекинга {rec[:, 2].mean():.4e} (σδ0 "
              f"{lr.sigma_delta:.4e})  [{time.time() - t0:.0f} с]", flush=True)
    res["haissinski"] = hs
    # 5. сдвиг моды 0 ≡ фактор удара (поперечный BBR, малый ток, без излучения, ξ = 0)
    by = im.Impedance([im.Resonator(5e6, 1.0, 15e9, "y", beta=1.0)])
    kf = im.kick_factor(by, st0, "y")
    ring0 = co.LumpedRing(**{**lr.__dict__, "xi_x": (0.0,), "xi_y": (0.0,), "axx": 0.0, "axy": 0.0, "ayy": 0.0})
    ts = []
    for Ib in (0.02e-3, 0.05e-3):
        fill = np.zeros(lr.h); fill[0] = Ib * lr.T0
        beam = co.Beam(ring0, fill, n_macro=20000, seed=4)
        beam.uy += 1e-6
        trk = co.Tracker(ring0, beam, by, long_range=False, window=12 * st0, nb=200, radiation=False)
        zs = []
        for n in range(3000):
            trk.step()
            c = beam.centroids()
            zs.append(c[2, 0] - 1j * c[3, 0])
        ph = np.unwrap(np.angle(np.array(zs)))
        nu_m = np.polyfit(np.arange(ph.size), ph, 1)[0] / (2 * math.pi)
        dnu_th = -Ib * lr.T0 * kf / (4 * math.pi * lr.E)
        dnu_tr = (nu_m - lr.nuy) % 1.0
        dnu_tr = dnu_tr - 1.0 if dnu_tr > 0.5 else dnu_tr
        ts.append(dict(Ib_mA=Ib * 1e3, theory=dnu_th, tracking=float(dnu_tr)))
        print(f"сдвиг моды 0 при {Ib * 1e3:g} мА: трекинг {dnu_tr:+.4e} / теория {dnu_th:+.4e}", flush=True)
    res["mode0"] = ts
    # 6. посгустковая ОС: декремент жёсткого сгустка ≡ g·β/2 за оборот (FIR на ν), шумовой пол
    fb_rows = []
    nu_f = lr.nuy % 1.0
    for gain in (0.02, 0.05):
        taps = co.BunchFeedback.design_taps(nu_f, n_taps=5, delay=1)
        fb = co.BunchFeedback(plane="y", gain=gain, taps=taps, delay=1)
        fill = np.zeros(lr.h); fill[0] = 1e-10
        ring0 = co.LumpedRing(**{**lr.__dict__, "xi_y": (0.0,), "ayy": 0.0, "axy": 0.0})
        beam = co.Beam(ring0, fill, n_macro=1)
        beam.uy[:] = 1e-6
        trk = co.Tracker(ring0, beam, None, feedback=[fb], radiation=False, longitudinal=False)
        a = []
        for n in range(400):
            trk.step()
            a.append(math.hypot(beam.uy[0], beam.py[0]))
        g_tr = -co.growth_fit(np.arange(400), np.array(a), (0.1, 1.0))
        H = fb.response(nu_f)                  # Σc·u(n − lag) = Re[A·e^{iθ}·H]; часть вдоль p — Re(−iH)
        g_small = gain * lr.betay / 2 * float(np.real(-1j * H))
        g_ex, _ = fb.closed_loop(nu_f, lr.betay)
        fb_rows.append(dict(gain=gain, taps=taps.tolist(), decrement_tracking=g_tr, decrement_exact=g_ex,
                            decrement_small_gain=g_small))
        print(f"ОС g = {gain}: декремент за оборот трекинг {g_tr:.6f} / точная петля {g_ex:.6f} / малое усиление "
              f"{g_small:.5f}", flush=True)
    res["feedback"] = fb_rows
    res["seconds"] = time.time() - t0
    save("validate", res)


# ============================================================================== СИЛА-26: продольная
def long_scan(currents_mA=(0.02, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0, 2.0, 4.0), zns=(0.1, 0.2, 0.35), n_macro=40000,
              turns=5000):
    t0 = time.time()
    lr, extra = ring26()
    out = dict(ring=lr.__dict__, imp=IMP, sigma_t0=lr.sigma_t(), runs={})
    for zn in zns:
        imp = model26(lr, extra, zn=zn, rw=False, bbr_t=False)
        rows = []
        lam_prev = None
        for I in currents_mA:
            Ib = I * 1e-3
            tau, lam, info = haissinski_tau(lr, imp, Ib)
            m, s = im.moments(tau, lam)
            fill = np.zeros(lr.h); fill[0] = Ib * lr.T0
            beam = co.Beam(lr, fill, n_macro=n_macro, tau_sampler=sampler_from(tau, lam), seed=3)
            trk = co.Tracker(lr, beam, imp, long_range=False, window=300e-12, nb=1200, transverse=False)
            rec = []
            for n in range(turns):
                trk.step()
                if n % 10 == 0:
                    c = beam.centroids(); sz = beam.sizes()
                    rec.append((n, c[4, 0], sz[2, 0], sz[3, 0]))
            rec = np.array(rec)
            tail = rec[rec[:, 0] >= turns // 2]
            rows.append(dict(Ib_mA=I, haissinski=dict(center=m, sigma=s, converged=info.get("converged")),
                             tracking=dict(center=float(tail[:, 1].mean()), sigma=float(tail[:, 2].mean()),
                                           sigma_delta=float(tail[:, 3].mean()),
                                           sigma_delta_std=float(tail[:, 3].std())),
                             trace=dict(turn=rec[:, 0].tolist(), sigma_t=rec[:, 2].tolist(),
                                        sigma_delta=rec[:, 3].tolist()),
                             lost_window=trk.lost_window))
            print(f"|Z/n| {zn}: {I} мА — σt Хаиссински {s * 1e12:.2f} / трекинг {tail[:, 2].mean() * 1e12:.2f} пс, "
                  f"σδ {tail[:, 3].mean():.3e} (σδ0 {lr.sigma_delta:.3e})  [{time.time() - t0:.0f} с]", flush=True)
        out["runs"][str(zn)] = rows
        zne = im.z_over_n_effective(imp, lr.sigma_t(), 1 / lr.T0)
        out.setdefault("boussard_mA", {})[str(zn)] = im.boussard_threshold(zne, lr.eta, lr.E, lr.sigma_delta,
                                                                           lr.sigma_t(), lr.T0) * 1e3
    out["seconds"] = time.time() - t0
    save("long", out)


# ============================================================================== СИЛА-26: TMCI / head-tail
def tmci_scan(currents_mA=(0.1, 0.2, 0.3, 0.45, 0.6, 0.8, 1.0, 1.4, 2.0), xis=(0.0, 1.0, 3.0, None), n_macro=20000,
              turns=3000, ky_scale=1.0):
    """Вертикальная неустойчивость одиночного сгустка: удар 1 мкм, рост центроида за turns оборотов. xi = None —
    проектный хроматизм реш. 26. Продольный BBR включён (удлинение сгустка), излучение и квантовый шум — да."""
    t0 = time.time()
    lr, extra = ring26()
    imp = model26(lr, extra, ky_scale=ky_scale)
    out = dict(imp=describe(imp), runs={}, ky_scale=ky_scale,
               k_y=im.kick_factor(imp, lr.sigma_t(), "y"), k_x=im.kick_factor(imp, lr.sigma_t(), "x"))
    out["slope_y_per_mA"] = -lr.T0 * out["k_y"] / (4 * math.pi * lr.E) * 1e-3
    for xi in xis:
        ring = co.LumpedRing(**{**lr.__dict__, **({} if xi is None else {"xi_y": (xi,), "xi_x": (xi,)})})
        key = "design" if xi is None else f"{xi:g}"
        rows = []
        for I in currents_mA:
            Ib = I * 1e-3
            tau, lam, info = haissinski_tau(lr, model26(lr, extra, rw=False, bbr_t=False), Ib)
            fill = np.zeros(lr.h); fill[0] = Ib * lr.T0
            beam = co.Beam(ring, fill, n_macro=n_macro, tau_sampler=sampler_from(tau, lam), seed=5)
            beam.uy += 1e-6 / math.sqrt(lr.betay)
            trk = co.Tracker(ring, beam, imp, long_range=False, window=300e-12, nb=800)
            a, zs = [], []
            for n in range(turns):
                trk.step()
                c = beam.centroids()
                a.append(math.hypot(c[2, 0], c[3, 0]))
                zs.append(c[2, 0] - 1j * c[3, 0])
            a = np.array(a)
            g = co.growth_fit(np.arange(turns) * lr.T0, a, (0.5, 1.0))
            sp = np.abs(np.fft.fft(np.array(zs[turns // 3:]) * np.hanning(len(zs[turns // 3:]))))
            fr = np.fft.fftfreq(len(sp))
            nu_peak = float(fr[int(np.argmax(sp))])
            rows.append(dict(Ib_mA=I, growth=g, final_amp_um=float(a[-1] * math.sqrt(lr.betay) * 1e6),
                             max_amp_um=float(a.max() * math.sqrt(lr.betay) * 1e6), nu_peak=nu_peak,
                             amp_trace=(a[::10] * math.sqrt(lr.betay) * 1e6).tolist()))
            print(f"ξ {key}: {I} мА — рост {g:+.1f} 1/с, амплитуда в конце {a[-1] * math.sqrt(lr.betay) * 1e6:.3g} мкм "
                  f"[{time.time() - t0:.0f} с]", flush=True)
        out["runs"][key] = rows
    out["tau_y"] = lr.tau_y
    out["seconds"] = time.time() - t0
    save("tmci" if ky_scale == 1.0 else f"tmci_x{ky_scale:g}", out)


# ============================================================================== СИЛА-26: многосгустковая RW
def cb_study(I0=0.2, xis=(0.0, 2.0, 5.0, None), n_macro=24, turns=3000):
    t0 = time.time()
    lr, extra = ring26()
    imp = model26(lr, extra)
    M = lr.h
    fill = co.uniform_fill(lr.h, I0, lr.T0)
    q = fill[0]
    out = dict(I0=I0, M=M, imp=describe(imp), theory={}, runs={})
    for pl in ("x", "y"):
        Pw = imp.poles(pl, lr.Trf, 300 * lr.T0)
        nu = lr.nux if pl == "x" else lr.nuy
        g = im.growth_rate(im.cb_tune_shifts_poles(Pw, M, nu, q / lr.E, lr.T0), lr.T0)
        mu = int(np.argmax(g))
        out["theory"][pl] = dict(mode=mu, growth=float(g[mu]), tau_ms=1e3 / g[mu], tau_turns=1.0 / (g[mu] * lr.T0),
                                 rad_damping=1.0 / (lr.tau_x if pl == "x" else lr.tau_y), spectrum=g.tolist())
        print(f"теория {pl}: мода {mu}, рост {g[mu]:.1f} 1/с ({1e3 / g[mu]:.2f} мс), излучение "
              f"{out['theory'][pl]['rad_damping']:.1f} 1/с", flush=True)
    mux, muy = out["theory"]["x"]["mode"], out["theory"]["y"]["mode"]
    # жёсткие сгустки (ξ = 0, излучение без квантового шума — у центроида из 10⁹ электронов он ничтожен) — эталон;
    # затем сгустки из макрочастиц с синхротронным движением, квантовым шумом и хроматизмом
    cases = [("жёсткие, ξ = 0", 0.0, 1)] + [(f"ξ = {'проектный' if xi is None else f'{xi:g}'}", xi, n_macro)
                                             for xi in xis]
    for key, xi, nm in cases:
        ring = co.LumpedRing(**{**lr.__dict__, **({} if xi is None else {"xi_y": (xi,), "xi_x": (xi,)})})
        beam = co.Beam(ring, fill, n_macro=nm, seed=7)
        rng = np.random.default_rng(2)
        beam.kick_bunches(dpy=1e-7 / math.sqrt(lr.betay) * rng.standard_normal(M),
                          dpx=1e-7 / math.sqrt(lr.betax) * rng.standard_normal(M))
        trk = co.Tracker(ring, beam, imp, short_range=False, long_range=True, t_max=300 * lr.T0, quantum=nm > 1,
                         longitudinal=nm > 1)
        rec = []
        for n in range(turns):
            trk.step()
            if n % 5 == 0:
                c = beam.centroids()
                rec.append((n, co.mode_amplitudes(c[2], c[3], M, ring.nuy)[muy],
                            co.mode_amplitudes(c[0], c[1], M, ring.nux)[mux],
                            float(np.max(np.hypot(c[2], c[3]))), float(np.max(np.hypot(c[0], c[1])))))
        rec = np.array(rec)
        gy = co.growth_fit(rec[:, 0] * lr.T0, rec[:, 1], (0.5, 1.0))
        gx = co.growth_fit(rec[:, 0] * lr.T0, rec[:, 2], (0.5, 1.0))
        out["runs"][key] = dict(growth_y=gy, growth_x=gx, turn=rec[:, 0].tolist(),
                                mode_y_um=(rec[:, 1] * math.sqrt(lr.betay) * 1e6).tolist(),
                                mode_x_um=(rec[:, 2] * math.sqrt(lr.betax) * 1e6).tolist(),
                                max_y_um=(rec[:, 3] * math.sqrt(lr.betay) * 1e6).tolist(),
                                max_x_um=(rec[:, 4] * math.sqrt(lr.betax) * 1e6).tolist())
        print(f"трекинг {key}: рост моды y {gy:+.1f} 1/с, x {gx:+.1f} 1/с (теория − излучение: "
              f"{out['theory']['y']['growth'] - 1 / lr.tau_y:.1f} / {out['theory']['x']['growth'] - 1 / lr.tau_x:.1f})"
              f"  [{time.time() - t0:.0f} с]", flush=True)
    out["seconds"] = time.time() - t0
    save("cb", out)


def mode_rate(t, a, floor=1e-3):
    """Скорость изменения амплитуды моды по участку, где она экспоненциальна: при росте — вторая половина записи,
    при спаде — от начала, пока амплитуда выше численного пола (max(floor·a0, 10·уровень хвоста записи))."""
    a = np.abs(np.asarray(a, float))
    if a[-1] >= a[0]:
        return co.growth_fit(t, a, (0.5, 1.0))
    lvl = max(floor * a[0], 10 * float(np.median(a[-len(a) // 4:])))
    m = a > lvl
    k = len(a) if m.all() else max(int(np.argmin(m)), 3)
    return float(np.polyfit(np.asarray(t)[:k], np.log(a[:k]), 1)[0])


# ============================================================================== СИЛА-26: посгустковая ОС
def fb_study(I0=0.2, gains=(0.0, 0.005, 0.01, 0.02, 0.05), noise_um=(0.0, 0.1, 1.0), turns=3000, n_macro=1):
    """Подавление многосгустковой RW-неустойчивости (жёсткие сгустки, ξ = 0 — худший случай) посгустковой ОС
    по вертикали: FIR 5 отводов на νy, задержка 1 оборот; удар ограничен max_kick; шум пикапа."""
    t0 = time.time()
    lr, extra = ring26()
    imp = model26(lr, extra)
    M = lr.h
    fill = co.uniform_fill(lr.h, I0, lr.T0)
    ring = co.LumpedRing(**{**lr.__dict__, "xi_y": (0.0,), "xi_x": (0.0,), "axx": 0.0, "axy": 0.0, "ayy": 0.0})
    nu_f = lr.nuy % 1.0
    taps = co.BunchFeedback.design_taps(nu_f, 5, 1)
    Pw = imp.poles("y", lr.Trf, 300 * lr.T0)
    gth = im.growth_rate(im.cb_tune_shifts_poles(Pw, M, lr.nuy, fill[0] / lr.E, lr.T0), lr.T0)
    mu = int(np.argmax(gth))
    out = dict(I0=I0, taps=taps.tolist(), runs=[], mode=mu, growth_theory=float(gth[mu]), rad=1.0 / lr.tau_y)
    for noise in noise_um:
        for gain in gains:
            fb = co.BunchFeedback("y", gain=gain, taps=taps, delay=1, noise=noise * 1e-6, max_kick=2e-6)
            dec, _ = fb.closed_loop(nu_f, lr.betay)
            beam = co.Beam(ring, fill, n_macro=1)
            rng = np.random.default_rng(2)
            beam.uy[:] = 1e-6 / math.sqrt(lr.betay) * rng.standard_normal(M)
            trk = co.Tracker(ring, beam, imp, short_range=False, long_range=True, t_max=300 * lr.T0,
                             feedback=[fb] if gain else [], longitudinal=False, quantum=False)
            rec = []
            for n in range(turns):
                trk.step()
                if n % 5 == 0:
                    a = np.hypot(beam.uy, beam.py) * math.sqrt(lr.betay)
                    rec.append((n, float(a.max()), float(np.sqrt(np.mean(beam.uy ** 2)) * math.sqrt(lr.betay)),
                                trk.last.get("fb_y_rms_kick", 0.0),
                                co.mode_amplitudes(beam.uy, beam.py, M, ring.nuy)[mu] * math.sqrt(lr.betay)))
            rec = np.array(rec)
            g = mode_rate(rec[:, 0] * lr.T0, rec[:, 4]) if not noise else float("nan")
            tail = rec[rec[:, 0] >= turns * 2 // 3]
            out["runs"].append(dict(noise_um=noise, gain=gain, growth=g, damping_fb=dec / lr.T0,
                                    net_expected=float(gth[mu]) - 1 / lr.tau_y - (dec / lr.T0 if gain else 0.0),
                                    final_max_um=float(rec[-1, 1] * 1e6), rms_um=float(tail[:, 2].mean() * 1e6),
                                    rms_kick_urad=float(tail[:, 3].mean() * 1e6),
                                    turn=rec[:, 0].tolist(), max_um=(rec[:, 1] * 1e6).tolist(),
                                    mode_um=(rec[:, 4] * 1e6).tolist()))
            print(f"шум {noise} мкм, g {gain}: рост моды {g:+.1f} 1/с (ожидание {out['runs'][-1]['net_expected']:+.1f}), "
                  f"СКО центроидов {tail[:, 2].mean() * 1e6:.4f} мкм, удар {tail[:, 3].mean() * 1e6:.4f} мкрад  "
                  f"[{time.time() - t0:.0f} с]", flush=True)
    out["sigma_y_um"] = math.sqrt(lr.eps_y * lr.betay) * 1e6
    out["seconds"] = time.time() - t0
    save("fb", out)


def main():
    sys.stdout.reconfigure(encoding="utf-8", line_buffering=True)
    what = sys.argv[1] if len(sys.argv) > 1 else "validate"
    if what == "ring":
        lr, extra = ring26(refresh=True)
        print(lr, extra)
    if what in ("validate", "all"):
        validate()
    if what in ("long", "all"):
        long_scan()
    if what in ("tmci", "all"):
        tmci_scan()
    if what in ("cb", "all"):
        cb_study()
    if what in ("fb", "all"):
        fb_study()
    if what in ("elegant", "elegant_tmci"):
        import collective_elegant
        collective_elegant.main(("long", "tmci") if what == "elegant" else ("tmci",))


if __name__ == "__main__":
    main()
