# -*- coding: utf-8 -*-
"""Опыт инструмента 14: подъём энергии и несколько машин в одном опыте (synchrotronsim.ramp, synchrotronsim.chain).

    py -3.14 ramp_check.py validate     # сверки: энергия на ходу ≡ сборке, адиабатика без СИ, ν_s, вихревые токи, слежение
    py -3.14 ramp_check.py fast         # Сибирь: быстрый подъём 450 → 2500 МэВ с квантовым СИ — трекинг цепочкой против огибающей
    py -3.14 ramp_check.py siberia      # Сибирь: огибающая подъёма по длительности, программа ВЧ, вихревые токи
    py -3.14 ramp_check.py sila_inj     # СИЛА-25: линак 6 ГэВ → септум → кольцо (статья ЯдФизИнж) — эффективность от смещения
    py -3.14 ramp_check.py transition   # протон через критическую энергию (FODO конструктора): скачок фазы против без скачка
    py -3.14 ramp_check.py all
Итоги — workspace/results/ramp/*.json; отчёт — ramp_report.py.
"""
import json
import math
import os
import sys
import time

import numpy as np

import ring_analysis as ra
import ring_cpp as rc
from synchrotronsim import beam as bm
from synchrotronsim import chain as cx
from synchrotronsim import ramp as rp
from synchrotronsim.machines import LATTICE_INFO

OUT = os.path.join("workspace", "results", "ramp")
SIB = dict(lattice=2, start_before_first_m=1.4335)
V_SIB, H_SIB = LATTICE_INFO[2]["rf"]                       # паспорт Сибири: 2,5 МВ, h = 75
E_INJ, E_TOP = 450.0, 2500.0                               # ввод из бустера Сибирь-1 и рабочая энергия Сибири-2
# камера изгибов для оценки вихревых токов — ДОПУЩЕНИЕ (нержавеющая сталь, толщина, полузазор)
EDDY = dict(sigma=1.35e6, d=1.5e-3, g=15e-3)


def save(name, obj):
    os.makedirs(OUT, exist_ok=True)

    def conv(o):
        if isinstance(o, dict):
            return {k: conv(v) for k, v in o.items()}
        if isinstance(o, (list, tuple)):
            return [conv(v) for v in o]
        if isinstance(o, np.ndarray):
            return conv(o.tolist())
        if isinstance(o, (np.floating, float)):
            v = float(o)
            return v if math.isfinite(v) else None
        if isinstance(o, np.integer):
            return int(o)
        return o

    with open(os.path.join(OUT, f"{name}.json"), "w", encoding="utf-8") as f:
        json.dump(conv(obj), f, ensure_ascii=False)
    print(f"→ {OUT}/{name}.json")


def sib_ring(E=E_INJ, radiation="off", volt=V_SIB, phase=180.0, backend=None, nsl=8):
    return rc.CppRing(nsl=nsl, radiation=radiation, apertures=None, design_mev=E, backend=backend,
                      rf=dict(volt_mv=volt, harmonic=H_SIB, phase_deg=phase), **SIB)


def matrix6(r):
    co = np.asarray(ra.closed_orbit(r, dims=6), float)
    _, M = ra.one_turn_matrix(r, orbit=co)
    return co, M


# ============================================================================ сверки
def validate():
    t0 = time.time()
    out = {}
    # (а) энергия на ходу ≡ сборке на этой энергии (квантовое СИ, ВЧ, RESET, копия), оба бэкенда
    Z = np.zeros((8, 6)); Z[:, 0] = np.linspace(-1e-3, 1e-3, 8); Z[:, 5] = 1e-3
    en = {}
    for be in ("ext", "pipe"):
        a = sib_ring(E_TOP, "quantum", phase=165.0, backend=be)
        b = sib_ring(E_INJ, "quantum", phase=165.0, backend=be)
        b.set_energy(E_TOP)
        d1 = float(np.max(np.abs(a.track(Z, 50) - b.track(Z, 50))))
        a.apply_perturb(dks=[(5, 1e-3)]); b.apply_perturb(dks=[(5, 1e-3)])
        d2 = float(np.max(np.abs(a.track(Z, 50) - b.track(Z, 50))))
        en[be] = dict(track=d1, after_reset=d2)
        a.close(); b.close()
    out["energy"] = en
    print("энергия на ходу ≡ сборке:", en)

    # (б) ν_s ядра против формулы при 450 и 2500 МэВ (без СИ, фаза 180°)
    r = sib_ring(E_INJ, "off")
    scal = rp.RingScaling.from_ring(r)
    nus = []
    for E in (E_INJ, E_TOP):
        r.set_energy(E)
        co, M = matrix6(r)
        lam = np.linalg.eigvals(M)
        q = np.sort(np.abs(np.angle(lam[np.angle(lam) > 0])) / (2 * np.pi))[0]
        nus.append(dict(E=E, kernel=float(q), formula=float(scal.nu_s(E, V_SIB, 0.0))))
    out["nu_s"] = nus
    print("ν_s:", nus)

    # (в) адиабатика без СИ: εx·p, εy·p постоянны; σδ, σz — по продольному инварианту (огибающая без СИ)
    r.set_energy(E_INJ)
    co, M = matrix6(r)
    sd0 = 3e-4
    st0 = sd0 * float(scal.eta(E_INJ)) * scal.T0 * rp.C_LIGHT / (2 * math.pi * float(scal.nu_s(E_INJ, V_SIB, 0.0)))
    Z = bm.matched_gaussian(M, 400, (20e-9, 2e-9, sd0 * st0), orbit=co, seed=1)
    prog = rp.EnergyProgram.cosine(E_INJ, E_TOP, 3000 * scal.T0)
    rfp = rp.RfProgram(volt=V_SIB)
    Zf, rec = rp.track_ramp(r, prog, Z, rf=rfp, record_every=25)
    env = rp.envelope(scal, prog, rfp, rec["eps"][0, 0], rec["eps"][0, 1], None, eps_z0=rec["eps"][0, 2],
                      radiation=False, n_out=400)
    p = rp.momentum(rec["E"])
    out["adiabatic"] = dict(turn=rec["turn"], E=rec["E"], epx_p=rec["eps"][:, 0] * p / (rec["eps"][0, 0] * p[0]),
                            epy_p=rec["eps"][:, 1] * p / (rec["eps"][0, 1] * p[0]),
                            epz_E=rec["eps"][:, 2] * rec["E"] / (rec["eps"][0, 2] * rec["E"][0]),
                            epz_env_end=float(env["sigma_delta"][-1] * env["sigma_z"][-1]),
                            epz_end=float(rec["eps"][-1, 2]), sigd=rec["sigma"][:, 5],
                            sigz=rec["sigma"][:, 4], env_t=env["t"] / scal.T0, env_sigd=env["sigma_delta"],
                            env_sigz=env["sigma_z"], alive=int(rec["alive"][-1]), n=400,
                            sigd_end=[float(rec["sigma"][-1, 5]), float(env["sigma_delta"][-1])],
                            sigz_end=[float(rec["sigma"][-1, 4]), float(env["sigma_z"][-1])])
    print(f"адиабатика: εx·p {out['adiabatic']['epx_p'][-1]:.4f}, εy·p {out['adiabatic']['epy_p'][-1]:.4f}, "
          f"εz·E {out['adiabatic']['epz_E'][-1]:.4f}, "
          f"σδ {rec['sigma'][-1, 5]:.4e}/{env['sigma_delta'][-1]:.4e}, σz {rec['sigma'][-1, 4]:.4e}/{env['sigma_z'][-1]:.4e}")
    r.close()

    # (г) вихревые токи: сдвиг хроматичности ядра против интеграла первого порядка (знак и величина)
    r = sib_ring(E_TOP, "off")
    r.set_rf(volt_mv=0.0)
    ed = rp.Eddy(**EDDY)
    S = rp._strengths(r)
    pdot = 20.0
    dl = np.linspace(-2e-3, 2e-3, 5)
    c0 = ra.chromaticity(r, dl, order=2)
    pert = rp.perturbation(S, E_TOP, pdot * float(rp.momentum(E_TOP)) ** 2 / E_TOP, eddy=ed)
    r.apply_perturb(**pert)
    c1 = ra.chromaticity(r, dl, order=2)
    est = rp.eddy_chromaticity(r, ed, pdot)
    out["eddy"] = dict(pdot_over_p=pdot, b2=ed.b2(pdot), kernel=[float(c1["xi_x"][1] - c0["xi_x"][1]),
                                                                  float(c1["xi_y"][1] - c0["xi_y"][1])],
                       formula=list(est), xi0=[float(c0["xi_x"][1]), float(c0["xi_y"][1])], chamber=EDDY)
    print("вихревые токи Δξ ядро", out["eddy"]["kernel"], "формула", est)
    r.close()

    # (д) равномерное рассогласование всех магнитов ×(1 + ε) при неподвижной частоте ВЧ: пучок уходит на δ = ε
    #     (от орбиты без рассогласования: у неё свой δ0 = −(1/β − 1)/αc от β < 1), частоты не меняются (частица с
    #     импульсом (1+ε)p0 в полях ×(1+ε) — та же динамика); изгибы — FSE (геометрия неподвижна)
    r = sib_ring(E_TOP, "off")
    S = rp._strengths(r)
    co0, M0 = matrix6(r)
    tun0 = ra.tunes_from_matrix(M0[:4, :4])
    res = []
    for eps in (-1e-3, 1e-3, 3e-3):
        mt = rp.Mistrack([s[0] for s in S], eps)
        r.apply_perturb(**rp.perturbation(S, E_TOP, 0.0, [mt]))
        co, M = matrix6(r)
        tun = ra.tunes_from_matrix(M[:4, :4])
        res.append(dict(eps=eps, delta=float(co[5] - co0[5]), x=float(co[0] - co0[0]), dnux=float(tun[0] - tun0[0]),
                        dnuy=float(tun[1] - tun0[1])))
    out["uniform_mistrack"] = res
    print("равномерное рассогласование:", res)
    # (е) рассогласование только квадруполей: сдвиг частот против (1/4π)·Σ∫β·Δk1 ds (узлы Гаусса внутри линз)
    quads = [s[0] for s in S if s[4] != 0.0 and not s[7]]
    r.apply_perturb()
    dq = []
    for eps in (1e-4, 1e-3):
        mt = rp.Mistrack(quads, eps)
        f = rp.mistrack_tune_shift(r, [mt], E_TOP)
        r.apply_perturb(**rp.perturbation(S, E_TOP, 0.0, [mt]))
        co, M = matrix6(r)
        tun = ra.tunes_from_matrix(M[:4, :4])
        dq.append(dict(eps=eps, kernel=[float(tun[0] - tun0[0]), float(tun[1] - tun0[1])], formula=list(f)))
    out["quad_mistrack"] = dq
    print("рассогласование квадруполей:", dq)
    r.close()
    out["time_s"] = time.time() - t0
    save("validate", out)


# ============================================================================ быстрый подъём Сибири с квантовым СИ
def fast(n=1000, ramp_turns=15000, flat_turns=15000, eps0=(30e-9, 3e-9), sd0=5e-4):
    """Сибирь как бустер: пучок 450 МэВ (ε и σδ — допущение), подъём до 2500 МэВ за ramp_turns оборотов (cos), стол
    flat_turns; трекинг цепочкой Source → Transfer → RingStage (квантовое СИ, ВЧ с программой фазы) против огибающей."""
    t0 = time.time()
    r = sib_ring(E_INJ, "mean")
    scal = rp.RingScaling.from_ring(r)
    co, M = matrix6(r)
    tw = cx.ring_twiss(r)
    r.close()
    T = scal.T0
    prog = rp.EnergyProgram.cosine(E_INJ, E_TOP, ramp_turns * T, flat1=flat_turns * T)
    rfp = rp.RfProgram(volt=V_SIB)
    nus = float(scal.nu_s(E_INJ, V_SIB, float(scal.U0(E_INJ))))
    st0 = sd0 * float(scal.eta(E_INJ)) * T * rp.C_LIGHT / (2 * math.pi * nus)
    src = cx.Source.twiss("бустер (допущение)", n, E_INJ, tw, eps0[0], eps0[1], sd0, st0)
    tr = cx.Transfer("канал (согласован)", offset=co)                 # центр пучка — на 6D-орбиту кольца
    rq = sib_ring(E_INJ, "quantum")
    st = cx.RingStage("Сибирь-2", rq, program=prog, rf=rfp, record_every=100, scal=scal)
    res = cx.Complex([src, tr, st], "Сибирь: ввод 450 МэВ → подъём → 2500 МэВ").run(seed=7, verbose=True)
    rq.close()
    rec = res.records["Сибирь-2"]
    out = dict(n=n, ramp_turns=ramp_turns, flat_turns=flat_turns, T0=T, V=V_SIB,
               track=dict(turn=rec["turn"], E=rec["E"], eps=rec["eps"], sigma=rec["sigma"], alive=rec["alive"],
                          phi=rec["phi"]),
               stages=[dict(name=s["name"], kind=s["kind"], n_alive=s["n_alive"], efficiency=s["efficiency"],
                            E_mev=s["E_mev"], eps=s["eps"], sigma=s["sigma"]) for s in res.stages],
               time_s=time.time() - t0)
    _fast_compare(out, scal, prog, rfp)
    save("fast", out)


def _fast_compare(out, scal, prog, rfp):
    """Огибающая со старта цепочки (собственные эмиттансы пучка на входе кольца; продольный — εz, а не σδ·σt выборки,
    которая не согласована с сепаратрисой) и отношения трекинг/огибающая по записям."""
    tr = out["track"]
    eps0 = np.asarray(out["stages"][1]["eps"], float)
    env = rp.envelope(scal, prog, rfp, eps0[0], eps0[1], None, eps_z0=eps0[2], n_out=600)
    out["env"] = {k: env[k] for k in ("t", "E", "eps_x", "eps_y", "sigma_delta", "sigma_z", "eps_x_eq",
                                      "sigma_delta_eq", "phi_s", "nu_s", "delta_max")}
    te = np.asarray(tr["turn"], float) * scal.T0
    eps = np.asarray(tr["eps"], float); sig = np.asarray(tr["sigma"], float)
    for k, (a, b) in (("eps_x", (eps[:, 0], env["eps_x"])), ("eps_y", (eps[:, 1], env["eps_y"])),
                      ("sigma_delta", (sig[:, 5], env["sigma_delta"])), ("sigma_z", (sig[:, 4], env["sigma_z"]))):
        e_on = np.interp(te, env["t"], b)
        out[f"rel_{k}"] = (a / e_on - 1.0)
        print(f"{k}: среднее |трекинг/огибающая − 1| = {np.nanmean(np.abs(a / e_on - 1.0)):.3f}, макс. "
              f"{np.nanmax(np.abs(a / e_on - 1.0)):.3f}, конец {a[-1]:.4e} / {e_on[-1]:.4e}")


def fast_env():
    """Пересчёт огибающей и сравнения по сохранённому fast.json (без трекинга)."""
    with open(os.path.join(OUT, "fast.json"), encoding="utf-8") as f:
        out = json.load(f)
    r = sib_ring(E_INJ, "mean")
    scal = rp.RingScaling.from_ring(r)
    r.close()
    T = scal.T0
    prog = rp.EnergyProgram.cosine(E_INJ, E_TOP, out["ramp_turns"] * T, flat1=out["flat_turns"] * T)
    _fast_compare(out, scal, prog, rp.RfProgram(volt=out["V"]))
    save("fast", out)


# ============================================================================ Сибирь: огибающая подъёма
def siberia():
    """Подъём 450 → 2500 МэВ (cos) разной длительности со стартом из равновесия 450 МэВ (после накопления);
    ВЧ — постоянные 2,5 МВ (паспорт) и программа «перенапряжение q = 4»; вихревые токи — оценка Δξ (камера —
    допущение EDDY) на максимуме ṗ/p."""
    r = sib_ring(E_INJ, "off")
    scal = rp.RingScaling.from_ring(r)
    r.set_rf(volt_mv=0.0)
    ed = rp.Eddy(**EDDY)
    xi_per = rp.eddy_chromaticity(r, ed, 1.0)                          # Δξ на единицу ṗ/p (1/с)
    r.close()
    T = scal.T0
    eps_x0 = float(scal.eps_x_eq(E_INJ)); sd0 = float(scal.sigma_delta_eq(E_INJ))
    rows = []
    curves = {}
    for dur in (0.01, 0.1, 1.0, 10.0, 100.0):
        for name, rfp in (("const", rp.RfProgram(volt=V_SIB)), ("q4", rp.RfProgram(overvoltage=4.0))):
            prog = rp.EnergyProgram.cosine(E_INJ, E_TOP, dur, flat1=max(0.05, 0.05 * dur))
            env = rp.envelope(scal, prog, rfp, eps_x0, 0.0, sd0, n_steps=40000, n_out=800)
            tt = np.linspace(0, dur, 2001)
            pdot = prog.rate(tt) * prog(tt) / rp.momentum(prog(tt)) ** 2
            i_end = int(np.argmin(np.abs(env["t"] - dur)))
            rows.append(dict(duration=dur, rf=name, eps_end_ramp=float(env["eps_x"][i_end]),
                             eps_eq_top=float(scal.eps_x_eq(E_TOP)), eps_final=float(env["eps_x"][-1]),
                             sigd_end_ramp=float(env["sigma_delta"][i_end]), min_tau_q=float(np.nanmin(env["tau_q"])),
                             survival=float(env["survival"][-1]), min_delta_max=float(np.nanmin(env["delta_max"])),
                             max_U=float(np.max(env["U"])), max_V=float(np.max(env["V"])),
                             pdot_max=float(np.max(pdot)), dxi_eddy=[xi_per[0] * float(np.max(pdot)),
                                                                     xi_per[1] * float(np.max(pdot))]))
            if name == "const" or dur == 1.0:
                curves[f"{name}_{dur:g}"] = {k: env[k] for k in ("t", "E", "V", "eps_x", "eps_x_eq", "sigma_delta",
                                                                 "sigma_delta_eq", "sigma_z", "delta_max", "tau_q",
                                                                 "phi_s", "nu_s", "survival")}
            print(f"T = {dur:g} с, ВЧ {name}: ε в конце подъёма {rows[-1]['eps_end_ramp']:.3e} "
                  f"(равновесие {rows[-1]['eps_eq_top']:.3e}), min τ_q {rows[-1]['min_tau_q']:.3e} с, "
                  f"доля живых {rows[-1]['survival']:.6f}, ṗ/p max {rows[-1]['pdot_max']:.3g} 1/с, "
                  f"Δξ вихр. {rows[-1]['dxi_eddy'][0]:+.3g}/{rows[-1]['dxi_eddy'][1]:+.3g}")
    save("siberia", dict(rows=rows, curves=curves, eddy=EDDY, xi_per_pdot=list(xi_per), T0=T,
                         taux_inj=float(scal.taus(E_INJ)[0]), taux_top=float(scal.taus(E_TOP)[0])))


# ============================================================================ СИЛА-25: линак → септум → кольцо
# статья ЯдФизИнж (PDF в корне): септум в 21 мм от невозмущённой орбиты → после бампа четырёх кикеров начальная
# амплитуда бетатронных колебаний ≈ 5 мм (при 17 мм — 2,5 мм); эффективность > 99 % (в выводах > 95 %); аксептанс
# 29 мм·мрад
PAPER = dict(eps=1e-9, sigma_delta=5e-4, sigma_z=(0.3e-3, 6e-3), septum=21e-3, amplitude=(5e-3, 2.5e-3),
             septum_alt=17e-3, acceptance=29e-6)


def sila_inj(n=256, turns=1000, offsets_mm=(2, 4, 5, 6, 7, 8, 10, 12, 14, 16), limit=0.05):
    """Ввод из линака 6 ГэВ в СИЛА-25 (реш. 1, 72 пм — решётка статьи ЯдФизИнж): пучок линака εx = εy = 1 нм,
    σδ = 5·10⁻⁴, σz = 0,3 мм (фотопушка), согласован с кольцом в точке ввода. Смещение — НАЧАЛЬНАЯ АМПЛИТУДА
    бетатронных колебаний введённого пучка относительно замкнутой орбиты после закрытия бампа (кикеры 3, 4 уводят
    его вместе с накопленным; в статье септум 21 мм → амплитуда ≈ 5 мм, 17 мм → 2,5 мм); сам бамп не моделируется —
    позиций кикеров СИЛА в БД нет. Точка ввода — плоскость наблюдения (середина прямого промежутка, βx 6,9 м;
    допущение). Кольцо — квантовое СИ, ВЧ 8 МВ; turns оборотов. Две камеры: Ø22 мм по всему кольцу (допущение БД) и
    без камеры (только динамическая апертура; потерянной считается частица за |x|, |y| > limit или нечисло)."""
    t0 = time.time()
    V, h = LATTICE_INFO[1]["rf"]
    rf = dict(volt_mv=V, harmonic=h, phase_deg=165.0)
    r0 = rc.CppRing(lattice=1, design_mev=6000.0, nsl=5, radiation="off", apertures=None)
    tw = cx.ring_twiss(r0)
    r0.close()
    rm = rc.CppRing(lattice=1, design_mev=6000.0, nsl=5, radiation="mean", apertures=None, rf=dict(rf))
    co = np.asarray(ra.closed_orbit(rm, dims=6), float)
    rm.close()
    out = dict(n=n, turns=turns, twiss=tw, orbit=co, paper=PAPER, cases={})
    for case, ap in (("chamber22", "db"), ("no_chamber", None)):
        r = rc.CppRing(lattice=1, design_mev=6000.0, nsl=5, radiation="quantum", apertures=ap, rf=dict(rf))
        rows = []
        for off in offsets_mm:
            src = cx.Source.twiss("линак 6 ГэВ", n, 6000.0, tw, PAPER["eps"], PAPER["eps"], PAPER["sigma_delta"],
                                  PAPER["sigma_z"][0])
            sep = cx.Transfer("септум", offset=co + np.array([off * 1e-3, 0, 0, 0, 0, 0]))
            st = cx.RingStage("СИЛА-25", r, turns=turns, record_every=50)
            res = cx.Complex([src, sep, st]).run(seed=11)
            Z = res.beam.Z
            ok = np.all(np.isfinite(Z), axis=1) & (np.abs(Z[:, 0]) < limit) & (np.abs(Z[:, 2]) < limit)
            alive = res.records["СИЛА-25"]["alive"]
            rows.append(dict(offset_mm=off, efficiency=float(ok.sum() / n), alive_turns=alive,
                             turn=res.records["СИЛА-25"]["turn"], A_mm_mrad=(off * 1e-3) ** 2 / tw["betax"] * 1e6))
            print(f"{case}: смещение {off} мм (A = {rows[-1]['A_mm_mrad']:.2f} мм·мрад) → эффективность "
                  f"{rows[-1]['efficiency']:.4f}  [{time.time() - t0:.0f} с]", flush=True)
        r.close()
        out["cases"][case] = rows
    out["time_s"] = time.time() - t0
    save("sila_inj", out)


# ============================================================================ переход γₜ (протон)
def fodo_proton(volt=0.2, h=8):
    """Протонное FODO-кольцо конструктора: 8 ячеек, 16 изгибов 2π/16, αc ≈ 0,2165, γₜ ≈ 2,149 (p0c ≈ 1785 МэВ)."""
    from synchrotronsim import lattice as lt
    cell = [lt.Drift(1.0), lt.Quad("QF", 0.3, 1.2), lt.Drift(0.5), lt.Bend("B", 1.5, 2 * math.pi / 16), lt.Drift(0.5),
            lt.Quad("QD", 0.3, -1.2), lt.Drift(0.5), lt.Bend("B", 1.5, 2 * math.pi / 16), lt.Drift(0.5)]
    return lt.Lattice("FODO-p", cell * 8, energy_mev=1500.0, rf=(volt, h))


def bucket_fraction(Z, scal, E, V, phase_deg):
    """Доля частиц внутри сепаратрисы своей устойчивой точки ВЧ (стационарная/движущаяся корзина, гамильтониан
    H = ½η·c_rf·δ² + (|q|V/(β²E·k))·[cos(φ + kz) + kz·sin φ], φ — фаза ядра, k = 2πh/c_rf). Устойчивая точка —
    z = 0 на устойчивой ветви (η·cos φ < 0), иначе kz = π − 2φ (полпериода в сторону). Возврат (доля в корзине
    опорной частицы, доля в любой корзине)."""
    from scipy.optimize import brentq
    from synchrotronsim import energy as en
    ok = np.all(np.isfinite(Z), axis=1)
    z, d = Z[ok, 4], Z[ok, 5]
    eta = float(scal.eta(E))
    crf = scal.T(E) * rp.C_LIGHT
    k = 2 * math.pi * scal.h / crf
    a = scal.qabs * V / float(en.beta2E(E, scal.pp))
    ph = math.radians(phase_deg)
    st = rp.stable_branch(scal, E, phase_deg)

    def H(kz, dd):
        return 0.5 * eta * crf * dd * dd + a / k * (np.cos(ph + kz) + kz * math.sin(ph))
    ks = 0.0 if st else math.pi - 2 * ph                    # устойчивая точка (kz)
    u0 = math.pi - 2 * ph if st else 0.0                    # неустойчивая (по модулю 2π)
    up = ks + (u0 - ks) % (2 * math.pi)                     # ближайшие неустойчивые справа и слева от ks
    cands = [x for x in (up, up - 2 * math.pi) if abs(x - ks) > 1e-12] or [ks + math.pi, ks - math.pi]
    Hs = H(ks, 0.0)
    ku = min(cands, key=lambda x: abs(H(x, 0.0) - Hs))      # сепаратриса — через седло с меньшим барьером
    Hu = H(ku, 0.0)
    g = lambda x: H(x, 0.0) - Hu                            # второй край по фазе — по другую сторону от ks,
    other = [x for x in cands if x != ku]                   # до второго седла (барьер выше или равен)
    other = other[0] if other else 2 * ks - ku
    try:
        k2 = brentq(g, *sorted((other, ks)))
    except ValueError:                                      # стационарная корзина: барьеры равны
        k2 = other
    a1, a2 = sorted((ku, k2))
    phi = k * z
    inside = []
    for shift in (0.0,) + tuple(2 * math.pi * n for n in (-3, -2, -1, 1, 2, 3)):
        x = phi - shift
        r = (H(x, d) - Hs) / (Hu - Hs)
        inside.append((x > a1) & (x < a2) & (r >= 0) & (r < 1))
    return float(np.sum(inside[0]) / len(Z)), float(np.sum(np.any(inside, axis=0)) / len(Z))


def transition(n=200, turns=8000, volt=0.2, h=8, sd0=1e-3, eps_t=1e-6, pc0=1500.0, pc1=2200.0, nsl=16,
               jumps=(True, False), seed=3, save_out=True):
    """Прохождение критической энергии протонами: FODO конструктора, подъём p0c pc0 → pc1 (cos-программа: Ė = 0 на
    краях — сгусток согласован с неподвижной корзиной на старте), ВЧ volt, h, фаза — программа "follow" со скачком
    φs → π − φs на переходе и без него. Сгусток n частиц, σδ = sd0, согласованная длина; итог: σz, σδ, εz по
    оборотам против неадиабатической теории (rp.transition_crossing), доля в корзине на столе."""
    from synchrotronsim import energy as en
    t0 = time.time()
    lat = fodo_proton(volt, h)
    M = lat.machine(931)
    mk = lambda: rc.CppRing(machine=M, design_mev=pc0, nsl=nsl, backend="ext", particle="proton",
                            start_before_first_m=1.0, rf=dict(volt_mv=volt, harmonic=h, phase_deg=0.0),
                            apertures=None, radiation="off")
    r = mk()
    scal = rp.RingScaling.from_ring(r)
    tw = cx.ring_twiss(r)
    T_lo, T_hi = scal.T(pc0), scal.T(pc1)
    duration = turns * 0.5 * (T_lo + T_hi)
    prog = rp.EnergyProgram.cosine(pc0, pc1, duration)
    # согласованная длина у стационарной корзины (U = 0 на старте cos-программы)
    nus0 = float(scal.nu_s(pc0, volt, 0.0))
    sz0 = abs(float(scal.eta(pc0))) * sd0 * scal.T(pc0) * rp.C_LIGHT / (2 * math.pi * nus0)
    Z0 = bm.twiss_gaussian(n, tw, eps_t, eps_t, sd0, sz0, None, seed)
    out = dict(n=n, turns=turns, volt=volt, h=h, sd0=sd0, sz0=sz0, alphac=scal.alphac, alpha1=scal.alpha1,
               gamma_t=float(scal.gamma_t), pc_t=float(scal.pc_t), duration=duration, nus0=nus0, cases={})
    for jump in jumps:
        rr = r if jump == jumps[0] else mk()
        rf = rp.RfProgram(volt=volt, transition_jump=jump)
        Z, rec = rp.track_ramp(rr, prog, Z0.copy(), rf=rf, record_every=10, scal=scal)
        eps_z0 = float(rec["eps"][0, 2])
        th0 = rp.transition_crossing(scal, prog, rf)
        # эмиттанс у перехода — по трекингу перед окном неадиабатичности (адиабатически он уже уменьшился)
        wb = (rec["t"] > th0["t_c"] - 8 * th0["T_c"]) & (rec["t"] < th0["t_c"] - 3 * th0["T_c"])
        eps_t = float(np.median(rec["eps"][wb, 2]))
        th = rp.transition_crossing(scal, prog, rf, eps_z=eps_t)
        V_end, ph_end = float(rec["V"][-1]), float(rec["phi"][-1])
        f_ref, f_any = bucket_fraction(Z, scal, float(rec["E"][-1]), V_end, ph_end)
        # максимум σδ и минимум σz в окне ±3T_c около перехода
        w = np.abs(rec["t"] - th["t_c"]) < 3 * th["T_c"]
        case = dict(jump=jump, turn=rec["turn"], t=rec["t"], E=rec["E"], phi=rec["phi"], alive=rec["alive"],
                    sigma_z=rec["sigma"][:, 4], sigma_delta=rec["sigma"][:, 5], eps_z=rec["eps"][:, 2],
                    mean_z=rec["mean"][:, 4], theory=th, eps_z_t=eps_t,
                    eps_z_growth=float(rec["eps"][-1, 2] / eps_z0),
                    in_bucket_ref=f_ref, in_bucket_any=f_any,
                    sigma_z_min_window=float(np.nanmin(rec["sigma"][w, 4])),
                    sigma_delta_max_window=float(np.nanmax(rec["sigma"][w, 5])),
                    t_sigma_z_min=float(rec["t"][w][np.nanargmin(rec["sigma"][w, 4])]))
        out["cases"]["jump" if jump else "no_jump"] = case
        print(f"скачок {'да ' if jump else 'нет'}: εz ×{case['eps_z_growth']:.3g}, в корзине {f_ref:.3f} (в любой "
              f"{f_any:.3f}); у перехода σz min {case['sigma_z_min_window'] * 1e3:.2f} мм (теория "
              f"{th['sigma_z'] * 1e3:.2f}), σδ max {case['sigma_delta_max_window']:.3e} (теория {th['sigma_delta']:.3e}); "
              f"T_c {th['T_c'] * 1e6:.2f} мкс = {th['T_c_turns']:.0f} об., T_nl {th['T_nl'] * 1e6:.2f} мкс  "
              f"[{time.time() - t0:.0f} с]", flush=True)
        rr.close()
    out["time_s"] = time.time() - t0
    if save_out:
        save("transition", out)
    return out


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    what = sys.argv[1] if len(sys.argv) > 1 else "validate"
    if what == "transition":
        transition()
    if what in ("validate", "all"):
        validate()
    if what in ("siberia", "all"):
        siberia()
    if what in ("fast", "all"):
        fast()
    if what == "fast_env":
        fast_env()
    if what in ("sila_inj", "all"):
        sila_inj()


if __name__ == "__main__":
    main()
