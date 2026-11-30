# -*- coding: utf-8 -*-
"""Нагрузка пучком, LLRF и схемы заполнения (инструмент 12 обзора): сверки модели и опыт на реш. 26.

    py -3.14 beamloading_check.py [validate|scan|gap|swap|all]   # → workspace/results/beamloading/*.json

A. Сверки (точечные сгустки, synchrotronsim.beamloading):
   1) равновесие жёстких сгустков — неподвижная точка карты трекинга; 2) фазор равномерного заполнения против
   замкнутой формулы; 3) Робинсон (пассивный резонатор, ±расстройка) — трекинг против формулы; 4) активный
   резонатор: баланс мощностей при оптимальной связи и компенсирующей расстройке; мода 0 с контуром LLRF —
   трекинг против формулы с эффективным импедансом Z/(1 + H·Z); 5) переходная нагрузка от пропуска (основной
   резонатор) — трекинг против равновесия.
B. Реш. 26, 200 мА (основная ВЧ — 10 тёплых резонаторов 350 МГц, R 2,6 МОм, Q0 36 000 каждый — ДОПУЩЕНИЕ,
   связь оптимальная; LLRF kp 0,5, ki 0,2 + тюнер; пассивный 3HC R 16 МОм, Q 31 000, +36 кГц — как в
   инструменте 8; макрочастицы с излучением и квантовым шумом):
   scan — расстройка 3HC при 200 мА: Хаиссински dualrf против трекинга и рост когерентной моды (порог моды 1);
   gap — пропуск 10 % при 3HC 40 и 60 кГц: фаза и длина сгустков по цугу, мода 0 (рост при пропуске у порога); swap —
   swap-out сгустка в середине цуга (3HC 60 кГц): отклик соседей и резонаторов. Старт и уставка фазы основной ВЧ —
   из равновесия dualrf с 3HC.
"""
import json
import math
import os
import sys
import time

import numpy as np

from synchrotronsim import beamloading as bl, dualrf as dr

OUT = os.path.join("workspace", "results", "beamloading")
E, U0, AC, C, H, V1 = 6e9, 2.605823042e6, 5.126601521e-05, 1110.0886397769, 1296, 8e6   # реш. 26 (bunch_ibs)
SD, TAUD = 1.1053154871e-3, 15.967992087e-3
T0 = C / bl.C_LIGHT
I0 = 0.2
PHI1 = math.pi - math.asin(U0 / V1)
NCAV, RCAV, Q0CAV = 10, 2.6e6, 36000.0                 # ДОПУЩЕНИЕ: основная ВЧ
HC = dict(n=3, R=16e6, Q0=31000.0, detune_hz=36e3)    # пассивный 3HC (инструмент 8, «тёплый»)
LL = dict(kp=0.5, ki=0.2, delay=1, tuner_gain=50.0)


def save(name, d):
    os.makedirs(OUT, exist_ok=True)
    p = os.path.join(OUT, f"{name}.json")
    with open(p, "w", encoding="utf-8") as f:
        json.dump(d, f, ensure_ascii=False, indent=1,
                  default=lambda o: o.tolist() if hasattr(o, "tolist") else (complex(o).real if isinstance(o, complex) else float(o)))
    print(f"  → {p}")


def main_cavity(current=I0):
    Pc = V1 ** 2 / (2 * NCAV * RCAV)
    return bl.Cavity(n=1, R=NCAV * RCAV, Q0=Q0CAV, beta=1 + current * U0 / Pc, active=True, name="основная")


def growth(A, T, skip=600):
    from scipy.signal import hilbert
    an = np.abs(hilbert(A - np.mean(A[-len(A) // 3:])))
    t = np.arange(len(A)) * T
    sel = slice(skip, len(A) - skip)
    return float(np.polyfit(t[sel], np.log(an[sel]), 1)[0])


# ---------------------------------------------------------------- A
def validate():
    out = {}
    # 1–2: пассивный 3HC, 50 мА, равномерно
    fill = bl.uniform_fill(H, 0.05, T0)
    mb = bl.MultiBunch(E, U0, AC, C, H, fill, [bl.Cavity(**HC)], ideal=dict(V=V1, phi=PHI1), sigma_delta=SD,
                       tau_delta=TAUD, quantum=False)
    ref, info = mb.equilibrium(tol=1e-13)
    Vb, seen = mb.periodic_phasor(0, ref, fill)
    mb.tau = ref[mb.bucket].copy(); mb.V[0] = Vb[0]
    mb.step()
    out["fixed_point"] = dict(dtau=float(np.max(np.abs(mb.tau - ref[mb.bucket]))), ddelta=float(np.max(np.abs(mb.delta))),
                              tau_eq_ps=float(ref[0] * 1e12), iterations=info["iterations"])
    _, _, k, a = mb._consts(0)
    d = np.exp(a * mb.Trf)
    Vb0, seen0 = mb.periodic_phasor(0, np.zeros(H), fill)
    closed = float(np.real(-k * fill[0] * (1 + d) / (1 - d)))
    out["closed_form"] = dict(seen=float(seen0[0]), closed=closed, diff=abs(float(seen0[0]) - closed))
    # 3: Робинсон, пассивный n = 1
    rob = []
    for df in (-10e3, 10e3):
        cav = bl.Cavity(n=1, R=5e6, Q0=1e4, detune_hz=df)
        fill = bl.uniform_fill(H, 0.1, T0)
        mb = bl.MultiBunch(E, U0, AC, C, H, fill, [cav], ideal=dict(V=V1, phi=PHI1))
        ref, _ = mb.equilibrium(tol=1e-13)
        Vb, _ = mb.periodic_phasor(0, ref, fill); mb.V[0] = Vb[0]
        sl = V1 * mb.w * math.cos(PHI1 + mb.w * ref[0]) + float(np.real(1j * mb.w * Vb[0] * np.exp(1j * mb.w * ref[0])))
        rate, ws = bl.robinson_rate(mb, 0, 0.1, sl)
        mb.tau = ref[mb.bucket] + 1e-12
        A = np.empty(6000)
        for n in range(A.size):
            mb.step(); A[n] = np.mean(mb.tau) - ref[0]
        rob.append(dict(detune_hz=df, tracking=growth(A, T0), formula=rate, fs_hz=ws / 2 / math.pi))
    out["robinson_passive"] = rob
    # 4: активный основной резонатор: мощности и мода 0 с контуром
    Vset = bl.phasor(V1, PHI1)
    loops = []
    for kp, ki, G in ((None, None, 0.0), (0.0, 0.05, 0.0), (0.5, 0.05, 0.0), (2.0, 0.05, 0.0), (0.5, 0.2, 0.0), (0.0, 0.01, 0.0),
                      (0.0, 0.0, 3.0), (0.0, 0.0, 10.0), (0.5, 0.2, 3.0)):
        ll = None if kp is None else bl.LLRF(setpoint=Vset, kp=kp, ki=ki, direct=G)
        mb = bl.MultiBunch(E, U0, AC, C, H, bl.uniform_fill(H, I0, T0), [main_cavity()], llrf=({0: ll} if ll else None))
        Ig, dfo = mb.compensate(0, Vset, I0)
        ref, _ = mb.equilibrium(tol=1e-13)
        Vb, _ = mb.periodic_phasor(0, ref, mb.fill); mb.V[0] = Vb[0]
        sl = float(np.real(1j * mb.w * Vb[0] * np.exp(1j * mb.w * ref[0])))
        rate, ws = bl.robinson_rate(mb, 0, I0, sl, ll)
        mb.tau = ref[mb.bucket] + 0.2e-12
        A = np.empty(5000)
        for n in range(A.size):
            mb.step(); A[n] = np.mean(mb.tau) - ref[0]
        p = mb.powers(0)
        loops.append(dict(kp=kp, ki=ki, direct=G, tracking=growth(A, T0), formula=rate, fs_hz=ws / 2 / math.pi,
                          detune_hz=dfo, powers=p))
    out["robinson_llrf"] = loops
    out["radiation_damping"] = 1.0 / TAUD
    # 5: переходная нагрузка от пропуска 10 % — точечные сгустки, основной резонатор с контуром
    mb = bl.MultiBunch(E, U0, AC, C, H, bl.train_fill(H, I0, T0, int(0.9 * H)), [main_cavity()],
                       llrf={0: bl.LLRF(setpoint=Vset, **LL)}, sigma_delta=SD, tau_delta=TAUD, quantum=False)
    mb.compensate(0, Vset, I0)
    t0 = time.time()
    for n in range(40000):
        mb.step()
    b, st, sd_, _ = mb.bunches()
    ref, info = mb.equilibrium(tol=1e-13)
    out["gap_point"] = dict(b=b, tau_track=st, tau_ref=ref[b], dmax=float(np.max(np.abs(st - ref[b]))), seconds=time.time() - t0,
                            dV=abs(mb._last[0][2] / Vset - 1), detune_hz=mb.dw[0] / 2 / math.pi)
    print(f"[A] неподвижная точка Δτ {out['fixed_point']['dtau']:.1e} с, δ {out['fixed_point']['ddelta']:.1e}; фазор против "
          f"формулы {out['closed_form']['diff']:.1e} В из {abs(closed):.3e}")
    for r in rob:
        print(f"    Робинсон Δf {r['detune_hz'] / 1e3:+.0f} кГц: трекинг {r['tracking']:+.2f}, формула {r['formula']:+.2f} 1/с")
    for r in loops:
        print(f"    LLRF kp {r['kp']} ki {r['ki']} прямая G {r['direct']:g}: мода 0 трекинг {r['tracking']:+.1f}, формула "
              f"{r['formula']:+.1f} 1/с")
    p = loops[0]["powers"]
    print(f"    мощности (опт. связь, компенсация): прямая {p['forward'] / 1e3:.1f} = стенки {p['wall'] / 1e3:.1f} + пучок "
          f"{p['beam'] / 1e3:.1f}, отражённая {p['reflected'] / 1e3:.3f} кВт; расстройка {loops[0]['detune_hz'] / 1e3:.3f} кГц")
    print(f"    пропуск 10 %: размах фазы по цугу {np.ptp(st) * 1e12:.3f} пс, трекинг против равновесия "
          f"{out['gap_point']['dmax'] * 1e15:.3f} фс")
    save("validate", out)
    return out


# ---------------------------------------------------------------- B
def haissinski(detune_hz, current=I0):
    """Равновесие Хаиссински с пассивным 3HC (dualrf): фаза основной ВЧ из баланса энергии (с потерей в 3HC), центр
    и длина сгустка — старт трекинга и уставка LLRF."""
    m = dr.DoubleRF(E / 1e6, U0 / 1e6, AC, C, H, V1 / 1e6, SD,
                    passive=[dict(n=HC["n"], Rs_ohm=HC["R"], Q=HC["Q0"], detune_hz=detune_hz)], current_a=current)
    s = m.solve()
    return dict(phi1=m.phi1, mean_t=s["mean_t"], sigma_t=s["sigma_t"], sigma_t0=s["sigma_t0"])


def ring(fill, n_macro=64, hc=True, main="active", seed=1, tau0=None, sigma_t0=50e-12, detune_hz=None, current=I0,
         phi1=PHI1, tau_s=0.0):
    """Реш. 26: основная ВЧ — активный резонатор с LLRF (main="active"; уставка V1·sin(φ1 + ωτ), компенсация пучка
    с фазой τ_s) или идеальная (main="ideal", V1 с фазой φ1); пассивный 3HC с расстройкой detune_hz. С 3HC φ1 и τ_s —
    из равновесия dualrf (haissinski): иначе сгустки стартуют на ~100 пс от равновесия и долго качаются."""
    cavs, llrf = [], {}
    Vset = bl.phasor(V1, phi1)
    if main == "active":
        cavs.append(main_cavity(current))
        llrf[0] = bl.LLRF(setpoint=Vset, **LL)
    if hc:
        h_ = dict(HC)
        if detune_hz is not None:
            h_["detune_hz"] = detune_hz
        cavs.append(bl.Cavity(**h_, name="3HC"))
    mb = bl.MultiBunch(E, U0, AC, C, H, fill, cavs, llrf=llrf, n_macro=n_macro, sigma_delta=SD, tau_delta=TAUD,
                       quantum=True, sigma_t0=sigma_t0, tau0=tau0, seed=seed,
                       ideal=(dict(V=V1, phi=phi1) if main == "ideal" else None))
    if main == "active":
        mb.compensate(0, Vset, current, tau_s=tau_s)
    return mb


def run(mb, n_turns, n_avg, every=100, label=""):
    """Трекинг с записью: средние по сгусткам за последние n_avg оборотов; каждые every оборотов — средняя длина,
    когерентная СКО центроидов (за вычетом гладкого хода по цугу), фазоры, мощности."""
    t0 = time.time()
    acc = None; k = 0
    hist = dict(turn=[], sigma_mean=[], tau_mean=[], coh=[], V=[[] for _ in mb.cav], P=[])
    for n in range(n_turns):
        mb.step()
        if n >= n_turns - n_avg:
            b, st, sd_, ss = mb.bunches()
            acc = np.vstack([st, ss]) if acc is None else acc + np.vstack([st, ss]); k += 1
        if n % every == 0:
            b, st, sd_, ss = mb.bunches()
            smooth = np.convolve(st, np.ones(15) / 15, mode="same") if st.size > 30 else np.mean(st)
            hist["turn"].append(n); hist["sigma_mean"].append(float(np.mean(ss))); hist["tau_mean"].append(float(np.mean(st)))
            hist["coh"].append(float(np.std((st - smooth)[8:-8] if st.size > 30 else st - smooth)))
            for i in range(len(mb.cav)):
                hist["V"][i].append([float(np.real(mb._last[i][2])), float(np.imag(mb._last[i][2]))])
            hist["P"].append(mb.powers(0) if mb.cav[0].active else None)
    b = mb.bunches()[0]
    print(f"  [{label}] {n_turns} оборотов за {time.time() - t0:.0f} с")
    return dict(b=b, tau=acc[0] / k, sigma=acc[1] / k, hist=hist)


SCAN = (36e3, 38e3, 40e3, 42e3, 45e3, 60e3, 80e3)


def scan(current=I0, dfs=SCAN, n_macro=48, turns=6000):
    """Расстройка пассивного 3HC при токе current: Хаиссински dualrf против трекинга (идеальная основная ВЧ),
    рост когерентной моды по СКО центроидов (обороты 3000…turns)."""
    rows = []
    for df in dfs:
        m = dr.DoubleRF(E / 1e6, U0 / 1e6, AC, C, H, V1 / 1e6, SD,
                        passive=[dict(n=HC["n"], Rs_ohm=HC["R"], Q=HC["Q0"], detune_hz=df)], current_a=current)
        s = m.solve()
        mb = ring(bl.uniform_fill(H, current, T0), n_macro=n_macro, main="ideal", detune_hz=df, tau0=s["mean_t"],
                  sigma_t0=s["sigma_t"], seed=5, current=current, phi1=m.phi1)
        coh, sig, turn = [], [], []
        t0 = time.time()
        for n in range(turns):
            mb.step()
            if n % 100 == 99:
                b, st, sd_, ss = mb.bunches()
                coh.append(float(np.std(st))); sig.append(float(np.mean(ss))); turn.append(n + 1)
                if n > 2000 and coh[-1] > 20 * coh[5]:
                    break
        coh = np.array(coh); tt = np.array(turn) * T0
        sel = tt > 3000 * T0 if np.sum(tt > 3000 * T0) > 5 else slice(10, None)
        g = float(np.polyfit(tt[sel], np.log(coh[sel]), 1)[0])
        b, st, _, _ = mb.bunches()
        F = np.abs(np.fft.fft(st - np.mean(st))); mu = int(np.argmax(F[1:])) + 1
        rows.append(dict(detune_hz=df, sigma_haissinski=s["sigma_t"], sigma_track=float(np.mean(sig[10:25])),
                         lengthening=s["sigma_t"] / s["sigma_t0"], growth=g, coh=coh, turn=turn, mode=(mu if mu < H / 2 else mu - H),
                         shot_noise=float(np.mean(sig[10:25]) / math.sqrt(n_macro)), seconds=time.time() - t0))
        r = rows[-1]
        print(f"    Δf {df / 1e3:.0f} кГц: σt Хаиссински {r['sigma_haissinski'] * 1e12:.2f} пс, трекинг {r['sigma_track'] * 1e12:.2f}; "
              f"когер. СКО {coh[5] * 1e12:.2f} → {coh[-1] * 1e12:.2f} пс (дроб. шум {r['shot_noise'] * 1e12:.2f}); рост {g:+.0f} 1/с, мода {r['mode']}")
    out = dict(current=current, n_macro=n_macro, rows=rows, radiation_damping=1.0 / TAUD, sigma_t0=s["sigma_t0"])
    save(f"scan_{int(round(current * 1e3))}ma", out)
    return out


GAP_DFS = (40e3, 60e3)                                    # 3HC: у порога моды 1 (σt 34 пс) и с запасом (16 пс)
SWAP_DF = 60e3


def gap(frac=0.9, dfs=GAP_DFS, n_macro=48, turns=10000):
    """Пропуск (1 − frac) при 200 мА, основная ВЧ с LLRF, пассивный 3HC с расстройками dfs; старт и уставка —
    равновесие dualrf. Плюс тот же цуг без 3HC."""
    fill = bl.train_fill(H, I0, T0, int(frac * H))
    out = dict(frac=frac, cases=[])
    sm = lambda a: np.convolve(a, np.ones(16) / 16, mode="valid")
    for df in dfs:
        hs = haissinski(df)
        mb = ring(fill, n_macro=n_macro, detune_hz=df, tau0=hs["mean_t"], sigma_t0=hs["sigma_t"], phi1=hs["phi1"],
                  tau_s=hs["mean_t"])
        r = run(mb, turns, turns // 3, label=f"цуг {frac:.0%}, 3HC {df / 1e3:.0f} кГц")
        tm = np.array(r["hist"]["tau_mean"])
        late = tm[len(tm) // 2:]
        out["cases"].append(dict(detune_hz=df, n_macro=n_macro, haissinski=hs, b=r["b"], tau=r["tau"], sigma=r["sigma"],
                                 hist=r["hist"], powers=mb.powers(0), detune_main_hz=mb.dw[0] / 2 / math.pi,
                                 mode0_early=float(np.ptp(tm[:len(tm) // 4])), mode0_late=float(np.ptp(late))))
        c = out["cases"][-1]
        print(f"    3HC {df / 1e3:.0f} кГц: фаза по цугу размах {np.ptp(r['tau']) * 1e12:.1f} пс; σt (по 16) "
              f"{np.min(sm(r['sigma'])) * 1e12:.1f}…{np.max(sm(r['sigma'])) * 1e12:.1f} пс (равномерно {hs['sigma_t'] * 1e12:.1f}); "
              f"мода 0 размах ⟨τ⟩ {c['mode0_early'] * 1e12:.1f} → {c['mode0_late'] * 1e12:.1f} пс")
    mb0 = ring(fill, n_macro=n_macro, hc=False, sigma_t0=9e-12)
    r0 = run(mb0, 9000, 3000, label=f"цуг {frac:.0%}, без 3HC")
    out["no_hc"] = dict(b=r0["b"], tau=r0["tau"], sigma=r0["sigma"], hist=r0["hist"])
    print(f"    без 3HC: размах фазы {np.ptp(r0['tau']) * 1e12:.2f} пс, σt {np.min(sm(r0['sigma'])) * 1e12:.2f}…"
          f"{np.max(sm(r0['sigma'])) * 1e12:.2f} пс")
    save("gap", out)
    return out


def swap(frac=0.9, df=SWAP_DF, n_pre=5000, n_post=3000, n_macro=48):
    fill = bl.train_fill(H, I0, T0, int(frac * H))
    hs = haissinski(df)
    mb = ring(fill, n_macro=n_macro, detune_hz=df, tau0=hs["mean_t"], sigma_t0=hs["sigma_t"], phi1=hs["phi1"],
              tau_s=hs["mean_t"], seed=3)
    run(mb, n_pre, 1, label="до swap-out")
    b0, st0, _, ss0 = mb.bunches()
    jx = len(b0) // 2
    j = int(b0[jx])
    q = float(mb.fill[j])
    nb = [int(b0[jx + k]) for k in (-1, 1, 10)]
    rec = dict(turn=[], neigh=[], V=[[] for _ in mb.cav], killed=j, detune_hz=df, P=[])
    for n in range(n_post):
        if n == 0:
            mb.kill(j)
        if n == 1:                                         # свежий сгусток: равновесный разброс, длина одной ВЧ
            mb.inject(j, q, tau=float(st0[jx]), sigma_t=9.1e-12, sigma_delta=SD)
        mb.step()
        b, st, _, _ = mb.bunches()
        pos = {int(x): i for i, x in enumerate(b)}
        rec["turn"].append(n)
        rec["neigh"].append([float(st[pos[x]]) for x in nb] + [float(st[pos[j]]) if j in pos else float("nan")])
        for i in range(len(mb.cav)):
            rec["V"][i].append(abs(mb._last[i][2]))
        rec["P"].append(mb.powers(0)["forward"])
    rec["neighbours"] = nb
    save("swap", rec)
    a = np.array(rec["neigh"])
    base = np.nanmean(a[-1000:, :], axis=0)
    print(f"    swap-out корзины {j}: отклонение соседей ±1 до {np.nanmax(np.abs(a[:, 0] - base[0])) * 1e12:.2f} / "
          f"{np.nanmax(np.abs(a[:, 1] - base[1])) * 1e12:.2f} пс; новый сгусток — {np.nanmax(np.abs(a[2:, 3] - base[3])) * 1e12:.1f} пс "
          f"от равновесия; |V| основной ВЧ ±{np.ptp(rec['V'][0]) / np.mean(rec['V'][0]) * 1e6:.1f}·10⁻⁶")
    return rec


def main():
    sys.stdout.reconfigure(encoding="utf-8", line_buffering=True)
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("validate", "all"):
        validate()
    if what in ("scan", "all"):
        scan()
        scan(0.1, dfs=(36e3,))
    if what in ("gap", "all"):
        gap()
    if what in ("swap", "all"):
        swap()


if __name__ == "__main__":
    main()
